# Drug-response prediction: labeled expression datasets for Galaxy ML

This project prepares **real baseline gene expression and experimentally measured
drug-response data** for conventional supervised ML. It includes completed
cisplatin datasets, reproducible Python code, intermediate tables, and SQL that
runs in the existing Galaxy **Query Tabular** tool. No transfer learning is used.

## Completed datasets

The worked example is **GDSC2 cisplatin, DRUG_ID 1005**, matched to **CCLE/DepMap
22Q2 protein-coding expression** by COSMIC ID. Expression is already RSEM
**log2(TPM + 1)**. Do not log-transform it again or treat it as raw counts.

| Item | Result |
|---|---:|
| Selected GDSC2 cisplatin fitted records | 760 |
| Records in largest exact concentration range | 669 |
| Other concentration ranges excluded | 91 |
| Matched expression samples | 487 |
| Gene features | 19,221 |
| Training samples | 389 |
| Training sensitive / resistant | 75 / 314 |
| Test samples | 98 |
| Test sensitive / resistant | 23 / 75 |
| Training-derived AUC cutoff | 0.874324 |

The concentration range retained is **0.004002–6 micromolar**. Records with
different ranges are not silently pooled: AUC depends on the screened interval.
The remaining 182 of the 669 response records do not have an unambiguous
COSMIC-to-DepMap mapping plus an available expression profile; their individual
reasons are saved in `steps/04_unmatched_responses.tsv`.

Labels are **1 = sensitive**, **0 = resistant**, using **AUC <= cutoff** for
sensitivity. These are response-derived, cohort-relative labels, not clinical
response categories. The cutoff is fitted on training responses only and frozen
for the test set. This is a paper-inspired labeling workflow, not an exact
reproduction of scDEAL's combined data, neural architecture, or benchmark splits.

### Files to upload into Galaxy

All files below are in `results/cisplatin_1005/`.

| File | Contents / intended use |
|---|---|
| `train_ml.tsv.gz` | 389 rows; 19,221 gene columns followed by `sensitive`; numeric-only training table |
| `test_ml.tsv.gz` | 98 rows; identical columns; held-out evaluation table |
| `all_labeled.tsv.gz` | 487 rows; `sample_id`, all gene columns, then `sensitive`; retain IDs for inspection |
| `train_metadata.tsv`, `test_metadata.tsv` | Row-aligned sample IDs, AUC, screening provenance, split and patient groups; **not ML features** |
| `preview.tsv` | Five rows and five genes plus label for quick inspection; **not the full ML dataset** |
| `label_rule.json` | Frozen cutoff, method, correlation, equality/tie policy |
| `audit.json` | Sample counts, exclusions, source URLs and SHA-256 checksums |
| `verification.json` | Integrity checks, SQL/Python parity, and a small untuned ML smoke test |
| `checksums.sha256` | Checksums of preparation outputs; verification report is created afterward |
| `steps/` | Numbered intermediate datasets to reproduce/inspect each operation |

The `.tsv.gz` files are ordinary gzip-compressed tab-separated text. Galaxy can
upload and decompress them; set their datatype to **tabular** if needed.
The first row contains column names. No index column is present in `*_ml.tsv.gz`.
Feature names retain the source's `SYMBOL (ENTREZ_ID)` notation for uniqueness.

## Run locally

Requires Python 3.10+ and sufficient disk space for the roughly 430 MB expression
source plus outputs. Dependencies are isolated in a virtual environment:

```bash
cd drug_response_prediction
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python download_data.py
python prepare_data.py --drug-id 1005 --seed 42
python -m unittest -v test_labeling.py
python verify_data.py
```

The downloader uses fixed source-file URLs, downloads to `.part` files before
renaming, and checks existing files against `data/raw/sources.json`. Downloaded
raw files are ignored by Git; the manifest is retained. The preparer verifies
checksums again before using inputs. Scripts resolve paths relative to their
own location, so they can also run from the repository root.

To prepare another drug, use its **GDSC2 drug ID**, not a guessed drug name:

```bash
python prepare_data.py --drug-id YOUR_GDSC2_ID --seed 42
python verify_data.py --results results/GENERATED_DRUG_DIRECTORY
```

By default the largest exact `(MIN_CONC, MAX_CONC)` stratum is selected; ties use
ascending minimum and maximum concentration. To override it, provide both
`--min-conc` and `--max-conc` using values from `02_concentration_ranges.tsv`.
The program rejects unresolved fitted-record duplicates, ambiguous relevant
ID mappings, nonfinite expression, constant training responses, and partitions
with only one response class. Inspect the audit instead of silently imputing or
averaging those cases. Use a fresh `--out` directory for a separate experiment.

## Every preparation step and its existing Galaxy tool

These are **manual Galaxy instructions**, with runnable SQL where needed. No
remote Galaxy history or `.ga` workflow has been created or executed. Tool names
and availability depend on the target server. Python outputs provide a complete
local execution and checkpoints for comparison.

### STEP 01 — Import and select the drug

**Existing tools: Upload Data; Filter data on any column using simple expressions;
Cut columns from a table; Query Tabular.**

Upload the fitted dose-response data. For an all-Galaxy path use the official
CSV counterpart of the Excel source:

<https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.csv>

Convert CSV to tabular with the available CSV-to-tabular converter, preserving
quoted fields. The Python path reads the official XLSX directly with openpyxl.
Do not split arbitrary CSV on commas using a text replacement tool.

Keep `DATASET = GDSC2` and `DRUG_ID = 1005`. In the release used here these are
original columns 1 and 8. Retain identifiers, AUC, LN_IC50, concentration bounds,
and fit provenance. `galaxy_sql/02_select_and_check.sql` provides a named-column
Query Tabular equivalent for selection and basic missing-value filtering.

**Python checkpoint:** `steps/01_selected_responses.tsv` — 760 records.

### STEP 02 — Clean responses and inspect concentration ranges

**Existing tools: Filter; Datamash; Sort; Unique; Query Tabular.**

1. Exclude missing/invalid sample IDs or nonfinite AUC. Do not replace missing
   responses with zero. Preserve excluded records separately.
2. With Datamash, group by `MIN_CONC, MAX_CONC` and count rows; sort descending
   by count. The first group here has 669 records at 0.004002–6 micromolar.
3. Filter to this exact concentration range. For floating-point comparisons,
   use the retained source values; a tiny equality tolerance can be used in a
   manual Galaxy expression, but do not merge distinct ranges.
4. Remove **fully identical rows** only. Group by `COSMIC_ID, DRUG_ID` and count
   records. Stop if multiple distinct fitted records remain for the same key.
   The provided `02_duplicate_check.sql` should produce no rows after cleaning.

SQLite casts malformed strings to zero, so the SQL selection example is not a
replacement for numeric validation. With unfamiliar user data, validate numeric
types explicitly before running SQL. The Python path performs strict validation.

**Python checkpoints:** `02_concentration_ranges.tsv`,
`02_excluded_responses.tsv` (91 records), `02_duplicate_counts.tsv`,
`02_clean_responses.tsv` (669 records).

### STEP 03 — Map stable cell-line identifiers

**Existing tools: Cut; Datamash; Join two Datasets; Query Tabular.**

Upload `sample_info_22Q2.csv`. Keep `DepMap_ID`, `COSMICID`, `patient_id`, and
`lineage`. Normalize COSMIC IDs to integer strings, so `12345.0` and `12345`
match. Rename `DepMap_ID` to `sample_id`, and `COSMICID` to `COSMIC_ID`.
Check that relevant mapping keys are one-to-one before joining. Do not use fuzzy
matching of names or arbitrarily take the first ambiguous mapping.

Join the response table to this mapping on COSMIC ID. Preserve unmatched rows.
Patient IDs will be used to keep related models together in the split, not as
predictive features.

**Python checkpoints:** `03_id_mapping.tsv`, `03_ambiguous_mapping.tsv`.

### STEP 04 — Join to baseline expression

**Existing tools: CSV-to-tabular conversion; Join two Datasets; Cut; Sort.**

Upload `CCLE_expression_22Q2.csv`. Its first column holds DepMap sample IDs;
remaining columns are gene expression. It already has samples in rows, so
**Transpose is unnecessary**. Rename the first column to `sample_id`.

Inner-join matched responses to expression by sample ID. Verify one expression
profile per sample and no nonnumeric/nonfinite features. Keep metadata separate
from gene columns. Preserve the unmatched-response table.

**Python checkpoints:** `04_matched_expression.tsv.gz` — 487 × 19,221 genes plus
sample ID; `04_unmatched_responses.tsv` — 182 unmatched response records.

### STEP 05 — Freeze a patient-grouped train/test split

**Existing tools: Query Tabular; Join two Datasets; Cut; Sort; Filter;
Train Test Split (group shuffle).**

The supplied `05_split_manifest.tsv` assigns each sample to train or test using
scikit-learn `GroupShuffleSplit`, seed 42, requested test-group fraction 0.2.
Groups are `patient_id`, falling back to `sample_id` when unavailable. The
split is made **before** learning the AUC cutoff and is not label-stratified.
This gives 389 training and 98 test samples.

For exactly the same partition in Galaxy, upload this manifest and join it to
the matched response/expression tables by sample ID. Filter on `split` to obtain
the two partitions. `galaxy_sql/05_join_split.sql` supplies the response join.
This avoids accidentally splitting related models across train and test.

To create a patient-grouped split directly in Galaxy, use the following steps.
The supplied manifest is generated by `prepare_data.py`, not downloaded source
data. AUC comes from the original fitted GDSC2 response table, not expression or
the manifest.

1. **Query Tabular — prepare response metadata.** Load the original
   `02_clean_responses.tsv` as `t1` and `03_id_mapping.tsv` as `t2`. For both,
   leave explicit column names blank, disable first-line column names, and skip
   one header line. Run [05_response_metadata.sql](galaxy_sql/05_response_metadata.sql)
   and enable output headers. It joins response c4 (COSMIC ID) to mapping c4,
   retaining mapping c1 (`sample_id`), response c17 (`AUC`), mapping c2
   (`patient_id`), and a `group_id` that falls back to sample ID for missing
   patient IDs. These positions apply to the original checkpoints; inspect
   headers if columns have been rearranged. Use the validated, one-to-one
   mapping from Step 03.
2. **Join two Datasets — append metadata to expression.** Inner-join the
   487-row matched expression table (first input, key column 1) to the metadata
   above (second input, key column 1). Sort both lexicographically by sample ID
   first if required. Handle headers separately from data. Keep all expression
   columns and append `AUC`, `patient_id`, `group_id`; remove the appended copy
   of sample ID with Cut if necessary. The result should have 487 data rows and
   19,225 columns: sample ID, 19,221 genes, AUC, patient ID, group ID. Check the
   actual output header before selecting columns. Do not load the wide
   expression matrix into Query Tabular: it exceeds SQLite's column limit.
3. **Train Test Split — group shuffle.** Use Galaxy's
   [Train Test Split tool](https://usegalaxy.eu/?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fbgruening%2Fsklearn_train_test_split%2Fsklearn_train_test_split%2F1.0.12.2&version=latest),
   select group shuffle, group by `group_id`, request test fraction 0.2, and set
   random seed 42. Retain sample IDs and metadata alongside each partition so
   assignments can be audited. The test fraction applies to groups, not rows.
   Exact tool field labels depend on the installed version. To reproduce the
   supplied partition exactly, use the supplied manifest; seed alone does not
   establish equivalence if inputs or splitting behavior differ.
4. **Cut and annotate — freeze the resulting manifest.** From each partition,
   extract sample ID and group ID, add a constant `split` column (`train` or
   `test`), and concatenate the two tables with one header. Save this as
   `05_split_manifest.tsv`. Verify every matched sample occurs exactly once
   and no group occurs in both partitions. For the supplied manifest, counts
   are 389 training and 98 test samples.
5. **Prepare the response checkpoint.** From each partition extract sample ID
   and AUC, add its `split` value, and concatenate with the header
   `sample_id,AUC,split` (tab-separated). Alternatively, join the new manifest
   to matched response metadata with [05_join_split.sql](galaxy_sql/05_join_split.sql).
   Save as `05_matched_responses_with_split.tsv` for Step 06.

Keep `sample_id`, `patient_id`, `group_id`, AUC, and split assignments out of
predictive features. Only gene columns enter the model. Learn the response
cutoff from training AUC only after freezing the split. Keep the 182-row
`04_unmatched_responses.tsv` exclusion report separate from splitting inputs.

For new data, a fresh group-aware split can also be generated in Python
(Galaxy's Jupyter interactive tool can run it when available), then uploaded as
a manifest. Generic random row splitting is not an equivalent patient-group split.

**Python checkpoints:** `05_split_manifest.tsv`,
`05_matched_responses_with_split.tsv`.

### STEP 06 — Generate response labels with Query Tabular

**Existing tool: Query Tabular (`iuc/query_tabular`). No new wrapper required.**

1. Input `05_matched_responses_with_split.tsv`.
2. Set its SQLite table name to `t1`.
3. Set column names to `sample_id,AUC,split`.
4. Configure a line filter to skip the first/header line. Headers must not become
   data rows. Use SQLite 3.25+ for the SQL window functions.
5. Paste the contents of `galaxy_sql/06_waterfall_labels.sql` into the output
   SQL query field. Request output column names/header if available.

The SQL sorts **training** AUC descending, calculates rank correlation, and
chooses the median if absolute rank/AUC correlation exceeds 0.95. Otherwise it
chooses the AUC at the point farthest from the line joining the endpoints.
The first descending-rank knee is chosen when distances tie. Absolute vertical
residuals and perpendicular distances have the same ordering for this line.

SQL compares squared correlation against `0.9025`, avoiding a dependency on a
SQLite square-root extension. It then applies the frozen cutoff to both splits:

```text
sensitive = 1 if AUC <= cutoff, otherwise 0
```

Constant or undersized training responses give no SQL result; treat this as an
error, not an empty valid dataset. The Python implementation explicitly fails.

**Python checkpoints:** `06_training_waterfall.tsv`, `06_labels.tsv`,
`label_rule.json`. The resulting cutoff is 0.874324. SQL and Python outputs are
independently compared in `verify_data.py`.

### STEP 07 — Create the final ML tables

**Existing tools: Join two Datasets; Filter; Cut; Sort.**

Join the label table to the expression matrix on `sample_id`. Sort consistently
by sample ID, filter by split, then use Cut to retain **gene columns followed by
`sensitive`**. Save sample IDs and all response metadata separately in exactly
the same row order.

Never include AUC, LN_IC50, drug-response Z_SCORE, fit quality, sample ID, split,
or patient ID as predictors: the target is derived from the response itself.
This project preserves all gene columns. Train-fitted scaling, zero-variance
filtering and supervised feature selection belong inside the later ML pipeline.

**Final outputs:** `train_ml.tsv.gz`, `test_ml.tsv.gz`, `all_labeled.tsv.gz`,
and their metadata tables.

## Use the finished data with existing Galaxy ML tools

1. Upload `train_ml.tsv.gz` and `test_ml.tsv.gz` as tabular data; enable header
   handling in the ML form. After decompression each has 19,222 columns.
2. Select **columns 1–19,221 as features**, and **column 19,222 (`sensitive`) as
   target**. If the tool requires separate datasets, use **Cut** to make the
   feature table and a one-column target table without changing row order.
3. Use **Pipeline Builder** (`sklearn_build_pipeline`) for, for example:
   - `VarianceThreshold` → `StandardScaler` → `LogisticRegression`;
   - or `VarianceThreshold` → `RandomForestClassifier`.
4. Tune using **Hyperparameter Search** (`sklearn_searchcv`) on training data
   only. Class weighting is a useful first option for these imbalanced labels.
   Scaling, imputation, feature selection, and any resampling must be fitted
   inside the training folds. If inner CV should also separate related models,
   provide group-aware folds; do not assume ordinary stratified CV does this.
5. Fit with **Fit a Model** (`sklearn_model_fit`), predict with **Model Prediction**
   (`model_prediction`), and evaluate with **Evaluate a Fitted Model** /
   **Classification Metrics** (`sklearn_fitted_model_eval`, `sklearn_clf_metrics`).
6. Report AUROC, average precision, balanced accuracy and confusion matrix.
   Predicted class-1 probability is a model score, not automatically a calibrated
   probability. Keep the held-out test set out of model selection.

These files are baseline **bulk-cell-line** data. They do not create observed
labels for unlabeled individual cells or establish bulk-to-patient validity.
For regression, use the measured AUC in the metadata as the target instead of
the binary label; keep it out of the features.

## Verification

`test_labeling.py` covers the median and knee branches, tied values, invalid
training inputs, and invariance to extreme held-out AUC values. `verify_data.py`
checks checksums, finite numeric values, row alignment against the full labeled
table, patient-group separation, frozen target values, SQL/Python equivalence,
and training/prediction with an untuned random forest. Its metrics are a usability
smoke test, not the result of a model-development study. No tool was executed on
a live Galaxy server; SQL was executed using local SQLite.

## Sources and Galaxy documentation

- [scDEAL publication, response-label Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9618578/)
- [GDSC screening documentation](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/)
- [GDSC fitted-data dictionary](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Fitted_Data_Description.pdf)
- [DepMap 22Q2 public release](https://doi.org/10.6084/m9.figshare.19700056) and its downloaded README
- [Query Tabular tool source and help](https://github.com/galaxyproject/tools-iuc/blob/main/tools/query_tabular/query_tabular.xml)
- [Datamash grouping in Galaxy](https://galaxyproject.github.io/foundry/patterns/tabular-group-and-aggregate-with-datamash/)
- [Galaxy ML tools](https://galaxyproject.org/bare/eu/usegalaxy/ml/)
- [Galaxy classification tutorial](https://training.galaxyproject.org/training-material/topics/statistics/tutorials/classification_machinelearning/tutorial.html)

The old GDSC RMA expression download returned HTTP 410 during preparation. This
project therefore uses the explicitly identified public CCLE RNA-seq release,
rather than claiming to reproduce the original microarray expression matrix.
Input file hashes and exact download URLs are recorded in `data/raw/sources.json`
and copied into each dataset's audit. Source data retain their providers' terms.
