# CellHit: paper-source datasets and Galaxy ML preparation

Carli, F., Di Chiaro, P., Morelli, M. et al. **Learning and actioning general
principles of cancer cell drug sensitivity.** Nature Communications 16, 1654
(2025). [Paper](https://doi.org/10.1038/s41467-025-56827-5).

This is a **separate project from FS4DRP**. It prepares the CellHit paper's
public inputs for regression; it does not claim to reproduce the published
performance or execute a Galaxy workflow. A separately requested local
random-forest baseline is reported below; it was not run in Galaxy.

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

Both downloaded files were verified against Zenodo's published checksums.
The aligned matrix contains **1,450 CCLE** and **12,747 TCGA** rows, with
**18,174 expression features**. All CCLE IDs occur in the archived `Model.csv`.
Among the exported CCLE rows, `ACH-000779` lacks `CellLineName`; its name
remains `NA`, without fabricating a name or discarding the identified row.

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

### Completed preparation: observed sizes

| Dataset | Samples | Drugs/features | Response records |
|---|---:|---:|---:|
| Aligned CCLE expression | 1,450 | 18,174 genes | — |
| GDSC matched to expression | 686 | 286 drugs | 169,208 |
| PRISM matched to expression | 887 | 6,337 drugs | 3,810,028 |
| Camptothecin example | 685 | 18,174 genes + one LN_IC50 target | 685 |

Expression matching excludes **60,559 GDSC** and **57,816 PRISM** records;
these remain available in the exclusion tables. Neither matched response
table has duplicate sample/drug pairs after its documented construction.
The example's feature and target files have exactly the same ordered IDs,
unique gene names, and finite numeric values. No model is trained during
dataset preparation; the separate local baseline below uses these exports.

## Local random-forest check: Camptothecin (completed)

At the user's request, [random_forest_baseline.py](./random_forest_baseline.py)
was run **locally, not in Galaxy**, on the prepared Camptothecin pair.
This is continuous LN_IC50 regression, not classification: there is no
percentage “accuracy” or ROC AUC to report.

- 685 samples, 18,174 expression features; sample IDs excluded from predictors.
- One shuffled 80/20 split, seed 42: **548 train / 137 held-out test**.
- One RandomForestRegressor: 200 trees, `max_features='sqrt'`,
  `min_samples_leaf=2`, unlimited depth, bootstrap enabled, random seed 42.
- No hyperparameter search, extra scaling, imputation or feature selection.
  Parameters were fixed before test evaluation; only training rows fit the forest.
- Comparator: a constant prediction equal to the **training** target mean.

| Model | Test R² | Test RMSE | Test MAE |
|---|---:|---:|---:|
| Random forest | **0.2886** | **1.6466** | **1.2593** |
| Training-mean predictor | −0.0009 | 1.9531 | 1.6197 |

The forest improves on the mean-response baseline on this split. R² of 0.289
is **not 28.9% accuracy**; it describes squared-error improvement relative
to the test-mean reference. RMSE/MAE are in the target's natural-log IC50
scale. This is one exploratory split for one drug, not paper-wide validation.
The upstream Celligner-alignment caveat below still applies. Reusing these
test results for subsequent parameter choice would make later comparisons
exploratory rather than untouched held-out evaluation.

Reproduce with the dependencies in [requirements.txt](./requirements.txt):

```bash
python random_forest_baseline.py
```

Saved outputs in [results/random_forest_camptothecin/](./results/random_forest_camptothecin/):
[metrics.tsv](./results/random_forest_camptothecin/metrics.tsv),
[predictions.tsv](./results/random_forest_camptothecin/predictions.tsv),
[train_ids.tsv](./results/random_forest_camptothecin/train_ids.tsv),
[test_ids.tsv](./results/random_forest_camptothecin/test_ids.tsv) and
[run.json](./results/random_forest_camptothecin/run.json), including input
hashes, parameters and library versions. These local results do not validate
the proposed Galaxy workflow.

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

### SelectKBest → random forest (completed locally)

The requested feature-selection run uses a pipeline of
`SelectKBest(f_regression) → RandomForestRegressor`. Five-fold shuffled CV
(seed 42) on the **548 training samples only** chooses k from
`[50, 100, 250, 500, 1000]` by negative MSE. The selector is fitted separately
inside every CV training fold, never on the full cohort before splitting.
The random-forest parameters remain identical to the original baseline.
The best k is **100 genes**; its CV RMSE, calculated as the square root of
mean fold MSE, is **1.4397**. The chosen pipeline is refitted on all training
samples before predicting the same 137 test samples.

| Model | Test R² | Test RMSE | Test MAE |
|---|---:|---:|---:|
| Original RF, all 18,174 genes | 0.2886 | 1.6466 | 1.2593 |
| SelectKBest, 100 genes → RF | **0.3752** | **1.5431** | **1.1690** |
| Training-mean predictor | −0.0009 | 1.9531 | 1.6197 |

Feature selection improved this split's scores, but this is an **exploratory
comparison on a previously inspected test split**, not fresh independent
confirmation or exact paper reproduction. R² is not percentage accuracy.
The selected features reflect univariate linear associations in training
data, not established causal mechanisms or MOA gene annotations; feature
p-values are not adjusted for multiple testing and are not discovery claims.

```bash
python random_forest_baseline.py --select-kbest
```

The original baseline outputs are preserved. New outputs are in
[results/selectkbest_random_forest_camptothecin/](./results/selectkbest_random_forest_camptothecin/):
[metrics.tsv](./results/selectkbest_random_forest_camptothecin/metrics.tsv),
[predictions.tsv](./results/selectkbest_random_forest_camptothecin/predictions.tsv),
[selected_features.tsv](./results/selectkbest_random_forest_camptothecin/selected_features.tsv),
[cv_results.tsv](./results/selectkbest_random_forest_camptothecin/cv_results.tsv)
and [run.json](./results/selectkbest_random_forest_camptothecin/run.json).
This run was **local, not Galaxy**.

### Pearson correlation: comparison with the paper

**Fixed 200-gene check:** `python random_forest_baseline.py --k 200` fits
SelectKBest (`f_regression`) on the same 548 training samples, then the same
200-tree RF, without tuning k. On the same 137 test samples it obtains
**Pearson r = 0.6007**, R² = 0.3519, RMSE = 1.5716 and MAE = 1.1950.
This is slightly below the 100-gene result (r = 0.6209). Outputs, including
the 200 selected genes, are preserved separately in
[results/selectkbest_200_random_forest_camptothecin/](./results/selectkbest_200_random_forest_camptothecin/).
This is another local exploratory comparison on the reused test split,
not an independent validation.

Pearson correlation has now been calculated directly from the saved 137
observed/predicted test pairs, **without retraining or changing predictions**.
The script now also records `Pearson_r` in its metrics output.

| Local Camptothecin model | Test Pearson r | Test R² |
|---|---:|---:|
| RF, all genes | 0.5434 | 0.2886 |
| SelectKBest, 100 genes → RF | **0.6209** | **0.3752** |

The training-mean predictor has undefined Pearson correlation because its
predictions are constant; its saved correlation is `NA`, not zero.
**R² = 0.3752 was never Pearson r = 0.3752 or percentage accuracy.**

For context, the [paper's Results and model-evaluation sections](https://www.nature.com/articles/s41467-025-56827-5)
report distinct types of correlation:

- The high score around **0.89** is an **aggregate, multi-drug** result for
  XGBoost with transcriptomic features and drug one-hot representations.
  Pooling responses across drugs includes between-drug variation; it is not
  a Camptothecin-only performance target.
- For **286 individual-drug all-gene models**, the reported median correlation
  is approximately **0.40**, with Venetoclax around **0.72** as the best model
  in that comparison. These are different drugs/protocols, not an exact
  Camptothecin reference score.
- The publication evaluates 20 split seeds and distinguishes pooled
  original-scale evaluation from per-drug evaluation. Our result is one
  reused 80/20 split. Per-drug affine target standardization alone does not
  change Pearson r, but pooling drugs with different means/scales changes
  what the aggregate correlation measures.

Our **r = 0.6209** is therefore in the range of the paper's individual-drug
correlations and above its reported all-drug median, but this **does not
establish matching paper performance for Camptothecin**. That requires the
drug-specific reference result and matching data, features and repeated
split protocol. No new tuning was performed to chase the pooled 0.89 score.
The already-inspected test split and upstream alignment caveats remain.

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
For the default example, expect **685 data rows and 18,176 columns** in the
joined table: ID in column 1, genes in columns 2–18,175 and target in column
18,176. Do not select the identifier or target as predictors.

### 2. Select another drug without local custom preprocessing

#### GDSC: exact files to upload

| File | Purpose |
|---|---|
| [gdsc_drug_catalog.tsv](./data/ml_ready/gdsc_drug_catalog.tsv) | Look up a drug's exact ID/name; not ML input |
| [gdsc_responses_long.tsv.gz](./data/ml_ready/gdsc_responses_long.tsv.gz) | Measured responses for all matched GDSC drugs |
| [features_celligner_ccle.tsv.gz](./data/ml_ready/features_celligner_ccle.tsv.gz) | Expression predictors shared across drugs |

Upload with **Upload Data**, decompress the `.gz` inputs and set the resulting
datatype to **tabular**. Do not upload `example_features.tsv.gz` as the
all-drug feature input: that example has already been restricted to Camptothecin.
These are already prepared exports; this step uses only existing Galaxy
tools but **does not start from raw source datasets**.

#### Worked example: Vinblastine, DrugID 1004

1. **Inspect the catalog.** Its columns are `DrugID`, `Drug`.
   Choose `1004` for Vinblastine (or another exact ID from the catalog).
2. **Remove beginning of a file:** remove the first line of the long response
   table so its header cannot be evaluated as numeric data. Keep the original
   headered dataset in the history. The data columns are:

   ```text
   c1 COSMICID    c2 DrugID    c3 Drug    c4 Y    c5 sample_id
   c6 OncotreeCode    c7 OncotreeSubtype
   c8 OncotreePrimaryDisease    c9 OncotreeLineage
   ```

3. **Filter data on any column using simple expressions:** condition
   `c2 == 1004`, with column 2 interpreted as numeric. Inspect the result:
   every row should have `1004` in column 2 and `Vinblastine` in column 3.
   For Camptothecin instead use `c2 == 1003`; do not filter on gene columns.
4. **Datamash:** input is the filtered data, without a header. Group by
   **column 5** (`sample_id`); operation **mean**, value **column 4** (`Y`).
   Enable sorting by the group key, or sort on column 5 first. Datamash
   returns two columns: `sample_id`, mean `Y`. This creates one target per
   cell line. The exported GDSC table has no duplicate sample/drug pairs,
   so averaging does not alter its values, but makes the grouping explicit.
5. **Add the target header:** using Upload's paste-text input, create a
   one-line tab-separated dataset with `sample_id` and `LN_IC50`. Use
   **Concatenate datasets** with this header first and Datamash's result
   second. Do not add a blank line. Rename the result `vinblastine_target`.
6. **Join two Datasets:** join the expression table's **column 1** to
   `vinblastine_target`'s **column 1**. Retain matched rows only; do not fill
   unmatched targets with zeros. Keep an unmatched-ID output if the wrapper
   supports one, or use **Compare two Datasets** on the ID columns to audit
   unmatched IDs separately. Most expression samples will not have this
   drug's response; they should not enter this drug's modeling cohort.
7. **Cut columns / header handling:** retain one `sample_id`, all 18,174
   genes and one `LN_IC50`; remove a duplicate join-key column if emitted.
   Inspect the actual joined header before choosing positions because join
   wrappers differ in whether they repeat the key. Use header-aware options
   if available. Otherwise, separate the headers before sorting/joining and
   restore exactly one combined header afterward with **Concatenate**. Do
   not allow a header to be joined/sampled as a cell line.
8. **Check and continue:** the final layout must be `sample_id`, 18,174
   expression features, `LN_IC50` (**18,176 columns**). Check unique IDs,
   numeric target and no missing target. Record the observed row count for
   Vinblastine; do not assume Camptothecin's 685 rows apply to every drug.
   Proceed to step 3 and split this joined table once. IDs and target are
   excluded from predictors. Do not paste X and y together by row number.

The catalog is only a lookup table: joining its drug name into X or using
other drugs' response values as gene predictors would change the task.

For PRISM, upload [prism_drug_catalog.tsv](./data/ml_ready/prism_drug_catalog.tsv),
[prism_responses_long.tsv.gz](./data/ml_ready/prism_responses_long.tsv.gz)
and the same expression table. Inspect that response table's header and
select its `DrugID`, `sample_id` and `Y` columns by their actual positions;
do not reuse GDSC's numeric column positions. Name its target `LFC`, not
`LN_IC50`. The two assay targets must remain separate analyses.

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
For the 685-row example, a scikit-learn 20% split yields **548 training and
137 test rows**; verify the installed Galaxy splitter's rounding behavior.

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

### Complete worked route: archived datasets → Camptothecin predictions

**Starting-point definition:** “raw” here means the downloaded, unmodified
paper-source files: the source/data ZIP and the supplied aligned Feather
matrix. The expression input is already processed by the authors. This is
**not a FASTQ → quantification → de novo Celligner reproduction**, nor a
GUI-only route from unprocessed transcriptomics. Preparation runs inside an
existing Galaxy Jupyter/Python interactive tool; subsequent modeling uses
the existing Galaxy ML tools described above.

| Stage | Galaxy operation | Saved result / acceptance check |
|---|---|---|
| A | Upload/download original ZIP and Feather | Original inputs and checksums in history |
| B | Galaxy Python interactive environment: extract, map IDs, filter and export | 685 matched Camptothecin samples; 18,174 predictors |
| C | Import TSVs; Join on sample ID | 685 rows; one ID, 18,174 genes, one LN_IC50 |
| D | One shuffled 80/20 split, seed 42 | 548 train / 137 test; disjoint sample IDs |
| E | Pipeline Builder + training-only SearchCV | Best fitted StandardScaler → Ridge pipeline and CV scores |
| F | Model Prediction + regression evaluation | 137 predictions, observed targets, regression metrics |
| G | Save/export history and workflow | Inputs, provenance, split IDs, fitted model and final outputs |

#### A. Bring the original inputs into a Galaxy history

Create the history `CellHit GDSC Camptothecin regression`. Use **Upload Data →
Paste/Fetch data** with the following URLs, one dataset per URL (or upload
the already verified local copies if remote fetching is unavailable):

```text
https://zenodo.org/records/14356698/files/raimondilab/CellHit-0.1.0-alpha.zip?download=1
https://zenodo.org/records/14356698/files/celligner_CCLE_TCGA.feather?download=1
https://zenodo.org/api/records/14356698
```

Keep the ZIP and Feather as binary inputs; do not convert either to tabular.
The JSON response is the Zenodo record. Rename these history datasets
`CellHit-0.1.0-alpha.zip`, `celligner_CCLE_TCGA.feather`, and
`zenodo_record.json`. Upload [download_sources.py](./download_sources.py),
[prepare_ml_data.py](./prepare_ml_data.py) and
[requirements.txt](./requirements.txt) as well. The ZIP is 67,774,092 bytes;
the Feather is 2,071,616,946 bytes. The verification script checks the
record's checksums, not just filenames or size.

#### B. Prepare the drug dataset inside Galaxy

Launch an existing **Jupyter/Python interactive tool** and select these
history inputs. Allocate several GB of RAM and enough scratch space for
the inputs, extraction and exported tables. Use the tool's documented input
mount/copy mechanism to place them in this working layout; mounting paths
and dataset filenames are server-specific, so do not assume local workstation
paths also exist inside Galaxy:

```text
cellhit_work/
  download_sources.py
  prepare_ml_data.py
  requirements.txt
  data/raw/
    CellHit-0.1.0-alpha.zip
    celligner_CCLE_TCGA.feather
    zenodo_record.json
```

In the interactive environment's terminal, change into `cellhit_work` and run:

```bash
python -m pip install -r requirements.txt
python download_sources.py
python prepare_ml_data.py --gdsc-drug-id 1003
```

If the environment cannot access package repositories, use an environment
with the listed dependencies preinstalled. With all three raw files staged,
the downloader does not need to fetch them again: it verifies them and
extracts the archived data/code. No trained-model download is needed.

The preparation performs these concrete transformations:

1. Read the Feather matrix, select `Source == CCLE`, retain the 18,174
   numeric expression columns and rename its `index` identifier to `sample_id`.
2. Read archived `GDSC2_fitted_dose_response_24Jul22.csv`: keep `COSMIC_ID`,
   `DRUG_ID`, `DRUG_NAME` and `LN_IC50` as the response fields.
3. Join its COSMIC identifier to `Model.csv`'s `COSMICID`, obtaining the
   stable `ModelID`/DepMap sample ID. Retain the archived `GDSC_drugs.csv`
   drug list and the helper's more-than-ten-record filter.
4. Match responses to available CCLE expression by ID. Save the excluded
   response records rather than silently discarding their provenance.
5. Select **Camptothecin, GDSC DrugID 1003**. Average repeated LN_IC50 values
   per sample if present (none occur in the prepared matched GDSC table).
   Keep only samples with observed responses; never infer or zero-fill labels.
6. Put X and y in identical sample order and check unique IDs/gene names and
   finite values. Export 685 rows with 18,174 predictors and one target.

The script also exports the complete GDSC and PRISM tables for later drugs;
these do not become additional predictors in this Camptothecin analysis.
Import the files below back into the history using the interactive tool's
documented export-to-history mechanism **before stopping the environment**:

- `data/ml_ready/example_features.tsv.gz`
- `data/ml_ready/example_target.tsv`
- `data/ml_ready/validation.json`
- `data/ml_ready/gdsc_drug_catalog.tsv`
- `data/ml_ready/gdsc_excluded_no_expression.tsv.gz`
- `data/raw/sources.json`

Keep the scripts and original inputs in the history too. If the server has
no interactive Python tool, perform this preparation locally with the same
scripts and upload the exports; explicitly record that preparation was
outside Galaxy. Do not claim ordinary Join/Cut tools can read the Feather
matrix or run arbitrary Python.

#### C–E. Join, split and train using existing Galaxy tools

Continue with **steps 1 and 3–5 above** (skip step 2 for the default example).
Join the two exported tables on `sample_id`; remove any duplicated join-key
column and verify the resulting schema before selecting numeric columns.
For the documented layout, select columns **2–18,175** as predictors and
**18,176** as the target. Split the whole paired table once, then connect
only the 548-row training partition to SearchCV. Use 5-fold training-only
CV with the alpha grid and pipeline specified above; do not let SearchCV
make an additional test holdout when the 137-row partition already exists.
Save the fitted best pipeline and all CV results, not just its unfitted
Pipeline Builder definition. The separate test partition must not influence
scaling, hyperparameters or feature selection.

#### F. Produce final per-cell-line predictions and metrics

Follow **step 6 above**. With **Cut**, create test gene-only input in training
column order, plus separate test-ID and observed-LN_IC50 tables. Supply only
the genes to Model Prediction, using the fitted best pipeline's regression
`predict` operation. Do not refit the scaler or model on the test data.

Save a human-readable final table with this schema:

```text
sample_id    observed_LN_IC50    predicted_LN_IC50    residual
```

There must be **137 prediction rows**. If the prediction wrapper preserves
input row order, use **Paste two files side by side** to combine the test IDs,
observed targets and predictions; check counts and header handling first.
If it reorders rows, join using preserved IDs instead—never guess the pairing.
Use **Compute** for `residual = observed_LN_IC50 - predicted_LN_IC50`.
Generate an observed-versus-predicted scatter plot and a residual plot using
the installed plotting tools. Save R², RMSE and MAE; optionally report Pearson
and Spearman correlations. Lower predicted LN_IC50 indicates greater predicted
sensitivity within this assay, not a patient treatment recommendation.

For the mean-response comparison, compute the **training** target mean with
Datamash. Use that single constant as every test prediction and calculate
its test MAE/RMSE/R² with the same scoring tool. This baseline must not use
the test-target mean. Do not tune again after inspecting the test scores.
No numerical model-performance results are supplied here: training and
prediction have not been run on a Galaxy server.

#### G. Preserve the complete analysis

Follow **step 7 above**, including the preparation inputs and script versions
in the saved history. Export the ordinary tabular/ML stages as a `.ga`
workflow after a successful invocation. An interactive Python session is
not automatically a reproducible batch workflow step: preserve its commands,
environment and exported datasets, and record this manual boundary in the
workflow annotation. Fully unattended raw-input preparation would require a
suitable installed batch tool/wrapper; none is supplied or claimed here.

Final deliverables are the source/checksum manifest, preparation validation,
train/test IDs, CV results, fitted pipeline, 137-row prediction/residual table,
regression metrics, plots, and exported history/workflow. This completes the
documented **paper-source-data → held-out ML predictions** route for one drug,
without asserting de novo RNA-seq processing or exact CellHit reproduction.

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
