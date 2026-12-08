# CellHit: paper-source datasets and Galaxy ML preparation

Carli, F., Di Chiaro, P., Morelli, M. et al. **Learning and actioning general
principles of cancer cell drug sensitivity.** Nature Communications 16, 1654
(2025). [Paper](https://doi.org/10.1038/s41467-025-56827-5).

This is a **separate project from FS4DRP**. It prepares the CellHit paper's
public inputs for regression; it does not claim to reproduce the published
performance, train models, or execute a Galaxy workflow.

## Data sources and scope

We use the paper's versioned [Zenodo record 14356698](https://doi.org/10.5281/zenodo.14356698),
not an unpinned current DepMap download. Its source archive is
`raimondilab/CellHit-0.1.0-alpha.zip`, containing source snapshot `13200ea`.
The [current author repository](https://github.com/raimondilab/CellHit) is useful
for context, but the archived metadata-processing implementation is used here.

| Input | Purpose |
|---|---|
| `GDSC2_fitted_dose_response_24Jul22.csv` | GDSC2 continuous natural-log IC50 labels (`LN_IC50`) |
| `GDSC_drugs.csv` | Author-selected GDSC drug IDs and drug metadata |
| `Repurposing_Public_23Q2_Extended_Primary_Data_Matrix.csv` | PRISM 23Q2 primary-screen log-fold-change viability labels, **not PRISM 2019 AUC** |
| `Repurposing_Public_23Q2_Extended_Primary_Compound_List.csv` | Compound IDs, names, targets and MOA |
| `Model.csv` | DepMap model IDs, COSMIC mapping and OncoTree metadata |
| `celligner_CCLE_TCGA.feather` | Author-supplied aligned CCLE/TCGA transcriptomic values, 2,071,616,946 bytes |
| Archived MOA/Reactome resources | Preserved for later biological feature selection; not regenerated here |

The archive includes the two response datasets and metadata. The large Feather
file is downloaded separately from the same Zenodo record. We export only its
`Source == CCLE` rows as training features. Patient/TCGA rows are not labeled
training examples. **These features are already Celligner-aligned values, not
raw RNA-seq counts or unmodified TPM. Do not log-transform them again.**

The paper describes GDSC2 and PRISM, MOA-primed models, and transfer to patient
transcriptomics. The scope here is a practical cell-line regression input layer.
Trained models, prediction archives, LLM weights, CRISPR/mutation datasets and
new patient sequencing are not required for this input layer and are not
downloaded. The supplied alignment is reused rather than rerunning Celligner.

## Rebuild locally

From this directory, with Python 3.12 and `curl` available:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python download_sources.py
python prepare_ml_data.py --gdsc-drug-id 1003
```

Allow several GB of disk and several GB of RAM. Downloads can resume, and
completed files are checked against the byte lengths and MD5 checksums published
by Zenodo. Local SHA256 hashes and download URLs are recorded in
[data/raw/sources.json](./data/raw/sources.json). An invalid completed file
causes an error rather than being silently accepted. Raw data and extracted
third-party source are ignored by Git, not deleted.

The downloader extracts the archived author source to [vendor/](./vendor/).
The preparation script calls only the archived metadata-construction helpers;
it does not load serialized models, execute training, or call an LLM.

## Prepared outputs

All tables use a header and tab separators. Compressed tables are ordinary
gzip TSVs; Galaxy can decompress them on upload.

| Output in [data/ml_ready/](./data/ml_ready/) | Meaning |
|---|---|
| `features_celligner_ccle.tsv.gz` | One row per CCLE `sample_id`, one column per aligned expression feature |
| `sample_catalog.tsv` | Cell-line names and metadata; not predictors |
| `feature_catalog.tsv` | Exact gene/feature names and order |
| `gdsc_responses_long.tsv.gz` | `sample_id`, `DrugID`, `Drug`, `Y`, tissue metadata; `Y` is LN_IC50 |
| `prism_responses_long.tsv.gz` | Same concept, plus `BroadID`; `Y` is PRISM LFC |
| `*_drug_catalog.tsv` | Exact names/IDs to use for drug selection |
| `*_excluded_no_expression.tsv.gz` | Response records without matching CCLE expression |
| `*_duplicate_pairs.tsv` | Repeated sample/drug pairs requiring explicit handling |
| `example_features.tsv.gz` | X for GDSC Camptothecin (`DrugID=1003`), matching target order |
| `example_target.tsv` | The same IDs plus one continuous `LN_IC50` target |
| `validation.json` | Actual dimensions, exclusions, assertions, versions and output hashes |

See [validation.json](./data/ml_ready/validation.json) for observed dimensions,
not paper-wide counts copied without checking. `sample_id` is an identifier,
never a predictive feature. Other response columns are not gene predictors.

### Response construction

The archived GDSC helper maps COSMIC IDs to `ModelID`, restricts to the
author's GDSC drug list and retains drugs with more than ten mapped records.
We then retain records with expression. We preserve all retained records in
the long table and report duplicate sample/drug pairs. For the single-drug
example, repeated records are **explicitly averaged in LN_IC50 space**. This
is an example-preparation choice, not a claim that the author loader aggregates
GDSC replicates identically. No target is computed from expression.

The archived PRISM helper drops missing responses, averages repeated BROAD
ID/sample records, then averages same-name/sample records, assigns its
numeric `DrugID`, and joins model metadata. This name-based collapse is
preserved for provenance, not asserted to preserve all chemical distinctions.
Numeric PRISM IDs are specific to this archived construction; retain the
catalog and BroadID mapping. No missing response is replaced by zero.

Both targets are continuous measurements; lower values generally indicate
greater sensitivity. GDSC LN_IC50 and PRISM LFC have different definitions
and scales. Do not concatenate them as one interchangeable target. Neither
is AUROC, classification accuracy, or a clinical response probability.

## Galaxy: existing-tool workflow

This recipe uses existing Galaxy tools; no new Galaxy wrapper is required
for the single-drug example. Tool availability and option labels vary by server.
Use a server with the Galaxy ML suite (for example inspect
[Galaxy Europe ML tools](https://galaxyproject.org/bare/eu/usegalaxy/ml/)).
If an ML wrapper is absent, an administrator must install it, or use an
available Galaxy Jupyter interactive environment. The recipe is documented,
**not yet executed or validated on a Galaxy server**.

### 1. Upload prepared inputs (recommended starting point)

Create a history named `CellHit GDSC Camptothecin regression`. Upload:

- [example_features.tsv.gz](./data/ml_ready/example_features.tsv.gz)
- [example_target.tsv](./data/ml_ready/example_target.tsv)
- [validation.json](./data/ml_ready/validation.json), for provenance

Set the decompressed feature and target datatype to **tabular**. Check header,
number of data rows, unique IDs and matching order. Join X and y with the
existing **Join two Datasets** tool using the `sample_id` column in both.
Keep one ID column and exactly one target. Ensure the header is handled as
a header, not as a sample; if needed separate it and restore it afterward.
The result is `sample_id`, all numeric expression columns, then `LN_IC50`.

### 2. Select another drug without local custom preprocessing

Upload the corresponding long response table, drug catalog, and
`features_celligner_ccle.tsv.gz`. Use **Filter** to select an exact `DrugID`.
Use **Cut** to retain sample ID and `Y`, and **Datamash** to group by sample ID
and calculate mean `Y` when repeated records exist. Record this aggregation.
Rename `Y` to `LN_IC50` for GDSC or `LFC` for PRISM. Join by sample ID to the
expression table and keep only matched finite targets. Audit unmatched rows.
Do not paste tables by row number unless their IDs/order have been verified.

Use ordinary tabular Join/Cut tools for the wide expression table; avoid
SQLite-based Query Tabular for thousands of genes (SQLite commonly limits
tables to 2,000 columns). Do not use expression, metadata or targets from the
FS4DRP folder as substitutes.

### 3. Create one paired train/test split

Split the **joined table once**, not X and y separately, with the installed
**Train-test Split / Split Dataset** tool: shuffled 80/20 split, seed 42.
Keep the header outside sampling. Save train/test IDs and verify they are
disjoint and cover the joined cohort. For a single drug there is one row per
cell line after aggregation. For multi-drug or replicate-preserving experiments,
split by cell-line ID first, then join all its measurements to the assigned
partition; random pair splitting leaks cell lines across partitions.

This simple 80/20 split is a new baseline protocol, **not the author's
tissue-based split**. The archived loader selects up to two cell lines per
OncoTree lineage for test and, subsequently, validation; source code and
seeds would be needed to reproduce that split exactly.

### 4. Specify an unfitted regression pipeline

Use **Pipeline Builder** (`sklearn_build_pipeline`) for:

```text
StandardScaler → Ridge
```

Keep ID and target columns out of X. Scaling belongs inside the pipeline,
not on the full cohort. A tree-based regressor is another possible baseline;
the Ridge example is not CellHit's MOA-primed XGBoost model. With many more
genes than cell lines, regularization is essential. Any variance filter,
imputation or learned feature selection must also be fitted inside training
folds. The supplied matrices are checked finite, so no missing-value
imputation is needed for the exported example.

### 5. Tune only on training data

Use **Hyperparameter Search** (`sklearn_searchcv`) with the unfitted pipeline,
5-fold training-only CV and alpha grid `[0.01, 0.1, 1, 10, 100]`. Select
negative MSE if available. Use the actual nested parameter name emitted by
Pipeline Builder (often `ridge__alpha`). Select all gene columns for X,
excluding `sample_id` and `LN_IC50`; select only `LN_IC50` for y. Keep the
test partition disconnected from SearchCV. Save the fitted best pipeline
and complete CV results. If the wrapper does not expose shuffled CV or a
requested scorer, record the installed behavior rather than claiming equivalence.

### 6. Predict and evaluate once

Use **Model Prediction** (`model_prediction`) with the **fitted** best pipeline
and test gene columns in training order. Use **Evaluate a Fitted Model**
(`sklearn_fitted_model_eval`) or installed regression scoring tools to obtain
R², MAE and MSE/RMSE. For RMSE use the square root of MSE. Pearson/Spearman
can be computed with **Datamash** from correctly paired observed/predicted
values. Compare against a predictor equal to the training mean. Report
negative R² honestly and leave correlations of constant predictions undefined.
Do not report classification accuracy or ROC AUC for these regression labels.

### 7. Save a reproducible workflow

Extract the successful history as a workflow, parameterize inputs/drug/seed,
record tool versions and column selections, and export the `.ga` file.
Mark joined inputs, split IDs, CV results, fitted model, predictions and
metrics as outputs. Keep dataset checksums with the history. No `.ga` file
is supplied here because this guide has not been run against a specific
Galaxy installation and its installed tool versions.

### Preparing from archived inputs inside Galaxy

If the server provides an existing **Jupyter/Python interactive tool**, upload
the source archive and Feather file plus the scripts in this directory,
install the listed dependencies in that environment, and run
`download_sources.py` / `prepare_ml_data.py`. If interactive network access is
disabled, upload the already downloaded inputs and Zenodo record first;
the downloader reuses verified files. Import the generated TSV files into
the history afterward using the interactive tool's documented export route.
Do not assume arbitrary Python scripts can be run by an ordinary Galaxy
tabular tool. De novo Celligner alignment and MOA model training require
the corresponding scientific environment and are not replaced by Join/Cut.

## Important limitations for interpretation and reproduction

- **Alignment boundary:** Celligner was learned upstream across cell lines
  and tumors. The supplied aligned representation is reused as fixed input.
  A new downstream held-out split does not establish a fully inductive,
  train-only transcriptomic-preprocessing benchmark. Recompute upstream
  preprocessing under an explicit evaluation protocol for that claim.
- **Scaling boundary:** the released loader includes a comment noting that
  scaling occurs before removing validation cells in its default path.
  Our exports do not run that scaler. The Galaxy recipe instead fits
  scaling inside training-only CV; this intentionally differs from legacy
  behavior and is not an exact numerical reproduction.
- **MOA boundary:** resources in the archive are preserved, but this initial
  example uses all aligned genes. It does not regenerate LLM pathway
  annotations, perform SHAP analysis, train MOA models or reproduce their
  reported advantages.
- **Patient boundary:** do not apply a model trained on these aligned values
  directly to unaligned patient counts/TPM. Match gene identifiers,
  processing, alignment and model input schema first. These research data
  do not establish clinical treatment recommendations.
- Check the original data providers' terms and the archive's LICENSE/NOTICE
  before redistribution; do not assume one source-code license covers all
  underlying datasets.

## References

- [Paper and data/code availability](https://www.nature.com/articles/s41467-025-56827-5)
- [Versioned source/data archive](https://zenodo.org/records/14356698)
- [Galaxy regression tutorial](https://training.galaxyproject.org/training-material/topics/statistics/tutorials/regression_machinelearning/tutorial.html)
- [Galaxy data manipulation tutorial](https://training.galaxyproject.org/training-material/topics/data-science/tutorials/data-manipulation-olympics/tutorial.html)
