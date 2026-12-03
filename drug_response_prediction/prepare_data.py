"""Prepare real GDSC/CCLE expression-response tables; no transfer learning."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit

from download_data import ROOT, SOURCES, sha256


def write_table(frame, path):
    compression = {"method": "gzip", "mtime": 0} if str(path).endswith(".gz") else None
    frame.to_csv(path, sep="\t", index=False, float_format="%.17g", compression=compression)


def waterfall(values):
    """Paper-inspired rule; sorted rank on x, viability AUC on y.

    Pearson correlation with fitted values equals abs(corr(rank, AUC)).
    Perpendicular distances have the same ordering as absolute vertical
    residuals from the endpoint line. Tied knees select the first sorted row.
    """
    y = np.sort(np.asarray(values, dtype=float))[::-1]
    if len(y) < 3 or not np.isfinite(y).all() or np.ptp(y) == 0:
        raise ValueError("Waterfall requires >=3 finite, nonconstant training responses")
    x = np.arange(1, len(y) + 1, dtype=float)
    r = float(abs(np.corrcoef(x, y)[0, 1]))
    line = y[0] + (x - 1) * (y[-1] - y[0]) / (len(y) - 1)
    residual = np.abs(y - line)
    knee = int(np.argmax(residual))
    linear = r > 0.95
    cutoff = float(np.median(y) if linear else y[knee])
    return {"method": "median" if linear else "waterfall_knee", "cutoff": cutoff,
            "abs_pearson_rank_auc": r, "knee_rank": knee + 1,
            "training_n": len(y), "tie_policy": "AUC <= cutoff is sensitive (1)",
            "fit_population": "training partition only", "linear_threshold": 0.95}, line, residual


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--drug-id", type=int, default=1005, help="GDSC2 drug ID; default cisplatin")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--test-size", type=float, default=0.2)
    p.add_argument("--min-conc", type=float, help="Use with --max-conc; otherwise largest exact range is selected")
    p.add_argument("--max-conc", type=float)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if not 0 < args.test_size < 1:
        p.error("--test-size must lie between 0 and 1")
    if (args.min_conc is None) != (args.max_conc is None):
        p.error("Supply both --min-conc and --max-conc")
    raw = ROOT / "data/raw"
    for name in SOURCES:
        if not (raw / name).exists():
            raise FileNotFoundError(f"Missing {name}; run python download_data.py first")
    source_manifest = json.loads((raw / "sources.json").read_text())
    for name in SOURCES:
        if sha256(raw / name) != source_manifest[name]["sha256"]:
            raise ValueError(f"Input checksum mismatch: {name}")
    # STEP 01: select a single screening dataset and compound identifier.
    screen = pd.read_excel(raw / "GDSC2_fitted_dose_response_27Oct23.xlsx")
    selected = screen.loc[(screen.DATASET == "GDSC2") & (screen.DRUG_ID == args.drug_id)].copy()
    if selected.empty or selected.DRUG_NAME.nunique() != 1:
        raise ValueError("Select one existing GDSC2 drug ID with one drug name")
    drug = str(selected.DRUG_NAME.iloc[0])
    out = args.out or ROOT / "results" / (re.sub(r"[^a-z0-9]+", "_", drug.lower()) + f"_{args.drug_id}")
    out.mkdir(parents=True, exist_ok=True)
    steps = out / "steps"
    steps.mkdir(exist_ok=True)
    write_table(selected, steps / "01_selected_responses.tsv")
    # STEP 02: numeric validation, exclusion audit, and duplicate inspection.
    clean = selected.copy()
    clean["AUC"] = pd.to_numeric(clean.AUC, errors="coerce")
    cosmic = pd.to_numeric(clean.COSMIC_ID, errors="coerce")
    valid_id = cosmic.notna() & np.isfinite(cosmic) & (cosmic % 1 == 0)
    valid = valid_id & np.isfinite(clean.AUC)
    excluded = selected.loc[~valid].copy()
    excluded["reason"] = "missing_or_invalid_COSMIC_ID_or_AUC"
    clean = clean.loc[valid].copy()
    clean["COSMIC_ID"] = cosmic.loc[valid].astype("int64").astype(str)
    ranges = clean.groupby(["MIN_CONC", "MAX_CONC"]).size().rename("record_count").reset_index()
    ranges = ranges.sort_values(["record_count", "MIN_CONC", "MAX_CONC"], ascending=[False, True, True])
    write_table(ranges, steps / "02_concentration_ranges.tsv")
    if ranges.empty:
        raise ValueError("No valid concentration ranges")
    min_conc = args.min_conc if args.min_conc is not None else float(ranges.iloc[0].MIN_CONC)
    max_conc = args.max_conc if args.max_conc is not None else float(ranges.iloc[0].MAX_CONC)
    same_range = (clean.MIN_CONC == min_conc) & (clean.MAX_CONC == max_conc)
    other_range = clean.loc[~same_range].copy()
    other_range["reason"] = "different_concentration_range"
    excluded = pd.concat([excluded, other_range], ignore_index=True)
    write_table(excluded, steps / "02_excluded_responses.tsv")
    clean = clean.loc[same_range].copy()
    if clean.empty:
        raise ValueError("No records match the selected concentration range")
    before_dedup = len(clean)
    clean = clean.drop_duplicates()
    counts = clean.groupby(["COSMIC_ID", "DRUG_ID"]).size().rename("record_count").reset_index()
    write_table(counts, steps / "02_duplicate_counts.tsv")
    if counts.record_count.max() > 1:
        raise ValueError("Conflicting fitted records: inspect duplicate_counts; no automatic averaging")
    if clean[["MIN_CONC", "MAX_CONC"]].drop_duplicates().shape[0] != 1:
        raise ValueError("Mixed concentration ranges: select comparable experiments before labeling")
    write_table(clean, steps / "02_clean_responses.tsv")
    # STEP 03: stable-ID mapping. Never use fuzzy cell-line names.
    info = pd.read_csv(raw / "sample_info_22Q2.csv", dtype=str)
    mapping = info.loc[info.COSMICID.notna(), ["DepMap_ID", "COSMICID", "patient_id", "lineage"]].copy()
    mapping["COSMIC_ID"] = pd.to_numeric(mapping.COSMICID, errors="raise").astype("int64").astype(str)
    mapping = mapping.drop(columns="COSMICID").rename(columns={"DepMap_ID": "sample_id"})
    ambiguous = mapping.loc[mapping.COSMIC_ID.duplicated(False) | mapping.sample_id.duplicated(False)]
    write_table(ambiguous, steps / "03_ambiguous_mapping.tsv")
    # Only relevant ambiguities block this drug, unrelated mappings are reported.
    if ambiguous.COSMIC_ID.isin(clean.COSMIC_ID).any():
        raise ValueError("Ambiguous sample mapping for selected drug; resolve before joining")
    mapping = mapping.drop_duplicates("COSMIC_ID", keep=False)
    write_table(mapping, steps / "03_id_mapping.tsv")
    matched = clean.merge(mapping, on="COSMIC_ID", how="left", validate="one_to_one", indicator=True)
    unmatched = matched.loc[matched._merge != "both"].drop(columns="_merge").copy()
    unmatched["reason"] = "no_COSMIC_to_DepMap_mapping"
    matched = matched.loc[matched._merge == "both"].drop(columns="_merge")
    # STEP 04: expression is protein-coding RSEM log2(TPM+1), already transformed.
    expression = pd.read_csv(raw / "CCLE_expression_22Q2.csv", index_col=0)
    expression.index.name = "sample_id"
    if expression.index.duplicated().any() or expression.columns.duplicated().any():
        raise ValueError("Duplicate expression sample or feature identifiers")
    no_expression = matched.loc[~matched.sample_id.isin(expression.index)].copy()
    no_expression["reason"] = "no_expression_profile"
    unmatched = pd.concat([unmatched, no_expression], ignore_index=True)
    write_table(unmatched, steps / "04_unmatched_responses.tsv")
    matched = matched.loc[matched.sample_id.isin(expression.index)].sort_values("sample_id").reset_index(drop=True)
    X = expression.loc[matched.sample_id].astype(float)
    if not np.isfinite(X.to_numpy()).all():
        raise ValueError("Nonfinite expression values; define training-only imputation before use")
    write_table(X.reset_index(), steps / "04_matched_expression.tsv.gz")
    # STEP 05: split by donor group before learning a response cutoff.
    # Related cell models from one patient cannot cross the held-out boundary.
    groups = matched.patient_id.fillna("").replace("", np.nan).fillna(matched.sample_id)
    train_idx, test_idx = next(GroupShuffleSplit(n_splits=1, test_size=args.test_size,
                                               random_state=args.seed).split(matched, groups=groups))
    matched["split"] = "test"
    matched.loc[train_idx, "split"] = "train"
    matched["group_id"] = groups
    write_table(matched[["sample_id", "group_id", "split"]], steps / "05_split_manifest.tsv")
    write_table(matched[["sample_id", "AUC", "split"]], steps / "05_matched_responses_with_split.tsv")
    # STEP 06: fit waterfall on training measurements only, then freeze it.
    train = matched.loc[matched.split == "train"]
    threshold, line, residual = waterfall(train.AUC)
    curve = train[["sample_id", "AUC"]].sort_values(["AUC", "sample_id"], ascending=[False, True]).reset_index(drop=True)
    curve["rank"] = np.arange(1, len(curve) + 1)
    curve["endpoint_line"] = line
    curve["absolute_residual"] = residual
    write_table(curve, steps / "06_training_waterfall.tsv")
    (out / "label_rule.json").write_text(json.dumps(threshold, indent=2) + "\n")
    matched["sensitive"] = (matched.AUC <= threshold["cutoff"]).astype(int)
    for split in ["train", "test"]:
        if matched.loc[matched.split == split, "sensitive"].nunique() != 2:
            raise ValueError(f"{split} has only one class; classification cannot be evaluated reliably")
    write_table(matched[["sample_id", "AUC", "split", "sensitive"]], steps / "06_labels.tsv")
    # STEP 07: final numeric-only ML tables; IDs/response/split stay in metadata.
    # Keep original features; scaling, variance filtering and selection belong in CV.
    labels = matched.set_index("sample_id").sensitive
    ml = X.copy()
    ml["sensitive"] = labels.loc[ml.index]
    write_table(ml.reset_index(), out / "all_labeled.tsv.gz")
    for split in ["train", "test"]:
        ids = matched.loc[matched.split == split, "sample_id"]
        write_table(ml.loc[ids].reset_index(drop=True), out / f"{split}_ml.tsv.gz")
        write_table(matched.loc[matched.split == split].reset_index(drop=True), out / f"{split}_metadata.tsv")
    write_table(ml.reset_index().head(5).iloc[:, list(range(min(6, ml.shape[1]))) + [ml.shape[1]]],
                out / "preview.tsv")
    audit = {"drug": drug, "drug_id": args.drug_id, "dataset": "GDSC2", "screen_release": "8.5, 27Oct2023",
             "expression_release": "DepMap 22Q2", "expression_units": "RSEM log2(TPM+1), protein coding",
             "screen_rows": len(screen), "selected_rows": len(selected), "excluded_response_rows": len(excluded),
             "invalid_response_rows": int((~valid).sum()), "other_concentration_range_rows": len(other_range),
             "concentration_range": {"min": min_conc, "max": max_conc, "units": "micromolar",
                                     "selection": "explicit" if args.min_conc is not None else "largest exact range"},
             "identical_duplicates_removed": before_dedup - len(clean), "unmatched_rows": len(unmatched),
             "matched_samples": len(matched), "gene_features": X.shape[1], "seed": args.seed,
             "requested_test_group_fraction": args.test_size, "split_unit": "patient_id; sample_id when absent",
             "class_counts": {split: {str(k): int(v) for k, v in matched.loc[matched.split == split, "sensitive"].value_counts().items()}
                              for split in ["train", "test"]}, "label_rule": threshold,
             "sources": source_manifest}
    (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    files = sorted(f for f in out.rglob("*") if f.is_file()
                   and f.name not in {"checksums.sha256", "verification.json"})
    (out / "checksums.sha256").write_text("".join(f"{sha256(f)}  {f.relative_to(out)}\n" for f in files))
    print(json.dumps({k: audit[k] for k in ["drug", "matched_samples", "gene_features", "class_counts", "label_rule"]}, indent=2))
    print(f"Saved ML datasets and intermediate tables to {out}")


if __name__ == "__main__":
    main()
