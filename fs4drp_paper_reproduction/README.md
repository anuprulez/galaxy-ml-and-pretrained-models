# Paper-source datasets for drug-response machine learning

**Current scope: dataset preparation only. No model training, no imposed
train/test split, and no comparison with previous analyses.**

Reference: Firoozbakht et al. (2024),
[Comparative evaluation of feature reduction methods for drug response prediction](https://doi.org/10.1038/s41598-024-81866-1).
[Author repository](https://github.com/faren-f/FS4DRP), pinned commit
`8172e773ee850fea16a131fe92b912f4becc6b0e`.

## Start here

The aligned data and table sizes are listed in
[data/ml_ready/README.md](./data/ml_ready/README.md).

- **Features:** expression, fixed Landmark-gene subset, author-supplied
  transcription-factor activities, and author-supplied pathway activities.
- **Target:** continuous PRISM drug-response AUC, for **1,448 drugs**, not 1,488.
- **Identifier:** `sample_id`, a stable DepMap `ACH-######` ID. It is not a
  predictive feature.
- **Orientation:** samples in rows, features/drugs in columns. All feature and
  target matrices share the exact same sample order.
- **Missing responses:** `NA`, never replaced by zero. Select one drug and
  exclude only its missing-response rows before applying an ML method.

The **475 × 1,448 AUC matrix** has cell lines in rows and drugs in columns.
Each value is an experimental dose-response measurement for one cell line
and one drug, not an RNA-seq-derived prediction. Lower AUC generally indicates
stronger growth inhibition. AUC is not AUROC, percent accuracy or a response
probability. The single-drug task uses one selected column as `y` and one
expression/activity table as `X`; the other drug-response columns are **not
predictors**. Missingness means that a selected drug can have fewer than
475 usable samples.

### Where the paclitaxel example came from

The two Step-1 upload files have different origins:

1. **Target:** download the original PRISM curve table (file 20237739).
   Match the original CCLE cohort, group by DepMap sample ID and drug name,
   and average the AUC records as the author code does. This produces the
   475 × 1,448 wide response matrix. Select the `paclitaxel` column.
   This is averaging experimental responses, **not** inferring AUC from RNA-seq.
2. **Features:** read `TF_gsea_PRISM.csv` from the pinned author repository.
   Preserve its 293 supplied TF activity scores and align by sample ID.
   These scores are expression-derived features, not raw gene-expression
   columns and not drug-response labels.
3. **Pairing:** one sample has a missing paclitaxel response. Remove that sample
   from both X and y, preserving it in a separate excluded-response table.
4. **Outputs:** [features.tsv.gz](./data/ml_ready/per_drug/paclitaxel_tf/features.tsv.gz)
   contains **474 × 293 predictors**, and
   [target.tsv](./data/ml_ready/per_drug/paclitaxel_tf/target.tsv) contains the
   same **474 IDs × one AUC target**. `sample_id` is an additional identifier
   column in each file, not included in those predictor/target dimensions.

This example was created with [make_drug_dataset.py](./make_drug_dataset.py).
The Galaxy-only routes below can create the same kind of pair using existing
tools; running that helper is **not** a required Galaxy workflow step.

## Original inputs used

These are the files specified by the author data instructions, not a newer
substitute expression release:

1. `CCLE_RNAseq_rsem_transcripts_tpm_20180929.txt.gz` — original 2018
   transcript-level TPM matrix.
2. `gencode.v19.genes.v7_model.patched_contigs.gtf.gz` — original annotation.
3. `secondary-screen-dose-response-curve-parameters.csv` — original PRISM
   secondary-screen dose-response table, public release v4.
4. The pinned author archive, including `Landmark_genes.rds`,
   `TF_gsea_PRISM.csv` and `PW_activity.rds`.
5. The paper's original supplementary PDF.

Full URLs, byte counts and SHA256 hashes are in
[data/raw/sources.json](./data/raw/sources.json). Author scripts/resources are
preserved under [vendor/](./vendor/) and are not executed for model training.

## What preparation does

[prepare_author_data.py](./prepare_author_data.py) implements the released
author preprocessing in a memory-bounded form:

1. Retain the CCLE samples present in PRISM using the released first-occurrence
   name-to-DepMap mapping. Reject missing/ambiguous mappings rather than invent
   IDs.
2. Compute `log2(TPM+1)` for each transcript. Apply the author's global mean
   expression filter `>0.2`, then average retained log-transformed transcript
   values within each Ensembl gene. This is **not** summing transcript TPM
   before logging; the author's operation order is retained.
3. Use the specified GENCODE annotation to associate Ensembl IDs and symbols.
   Preserve the released script's literal renaming separately from an
   explicitly gene-ID-matched version (see the important issue below).
4. Reconstruct the response table by averaging all available fitted records
   for each sample/drug, following the released code. It does **not** prefer
   MTS010 or retain a separate concentration/screen subset. Missing values
   propagate as in R's `mean()` without `na.rm=TRUE`.
5. Use the author's **supplied** 293-TF GSEA activities and 14-pathway PROGENy
   activities unchanged; only row order is aligned by sample ID. No new ULM
   estimator, pathway weights or regulon set is substituted.
6. Export interoperable compressed TSV matrices, catalogs, missingness counts
   and validation checks. No feature selection is learned from response
   labels, no standardization is newly fitted, and no estimator is trained.

## Important reproduction issues: do not overlook these

### Released gene-label ordering

The released R preprocessing selects expression genes in expression order,
but assigns symbols selected from GTF annotation order using `%in%` rather
than an ID-matched join. The audit finds **21,438 Ensembl-to-symbol order
mismatches**. Keeping the same number of columns does not establish that the
labels correspond to the correct genes.

The exports therefore distinguish:

| Naming mode | Use | Status |
|---|---|---|
| `expression_author_code` / `landmark_author_code` | Investigating the literal released preprocessing | Preserves the documented label-order issue; not recommended for biological interpretation |
| `expression_gene_id_matched` / `landmark_gene_id_matched` | Expression with symbols correctly joined by Ensembl ID | Explicit labeling correction; not claimed to match an unavailable final author matrix |
| `expression_ensembl` | Unambiguous Ensembl identifiers | No symbol-order substitution; retains versioned IDs |
| `tf_activity_author`, `pathway_activity_author` | The exact supplied activity matrices | Values preserved; their internal generation cannot be independently established from the supplied matrices alone |

Both symbol-based expression modes have 21,408 columns after averaging
duplicate symbols, but their values/labels differ. The Ensembl matrix has
21,438 columns. See the [complete gene-renaming audit](./data/processed/gene_renaming_audit.tsv).
There is **no claim that the corrected version reproduces the published model
results**. Clarification or final processed matrices from the authors would be
needed to resolve which naming was used for those results.

### Cell count

The released-input reconstruction and both supplied activity tables contain
**475 samples**, all with identical IDs. The paper describes 480 cell lines.
No additional five cells are fabricated or filled. This discrepancy is
recorded in [validation.json](./data/ml_ready/validation.json).

### Modeling stage is intentionally deferred

The public repository also lacks some intermediate files and implementations
needed for all published comparisons. Preparing these tables is not a claim
that the full paper has been reproduced. The current task ends at validated
ML-input datasets. Its released global filtering/aggregation choices are
retained for traceability, not presented as a new leakage-controlled modeling
protocol.

## Rebuild datasets

Python 3.12.3 was used. Only the small Python
[requirements](./requirements.txt) are needed; R model packages, TensorFlow,
PyTorch and scikit-learn are **not required** for this data-preparation step.

```bash
pip install -r requirements.txt
python download_sources.py
python prepare_author_data.py
python export_ml_datasets.py
```

Downloads and large generated matrices are kept locally but ignored by Git.
The supplied feature resources are extracted from the pinned author archive.
The input download script reuses existing files and verifies recorded hashes.

## Create an input/target pair for any regressor

First find the exact compound name in
[drug_catalog.tsv](./data/ml_ready/drug_catalog.tsv). For example:

```bash
python make_drug_dataset.py \
  --drug paclitaxel \
  --features tf_activity_author \
  --output-dir data/ml_ready/per_drug/paclitaxel_tf
```

This writes:

- `features.tsv.gz`: `sample_id`, then numeric predictors.
- `target.tsv`: the same `sample_id` order, then continuous `AUC`.
- `excluded_missing_responses.tsv`: samples omitted because this drug lacks a
  finite response.
- `dataset.json`: dimensions and provenance. No split or model is created.

For biological interpretation of gene expression, choose
`--features expression_gene_id_matched` or `expression_ensembl` and retain the
label-correction caveat. Use the explicitly named `author_code` variants only
when investigating the released preprocessing behavior.

In Galaxy, upload the feature and target TSVs, join by `sample_id` if a single
table is required, use `AUC` as the target and exclude `sample_id` from the
predictors. AUC is a response measurement—not classification accuracy and not
a probability. Any new scaling, imputation or response-driven feature
selection should be fitted on training folds at the later modeling stage.

## Galaxy workflow: existing tools only

**This is an executable workflow recipe, not a record of models already run.**
No new Galaxy tool, ToolShed wrapper, or command-line model-training script is
required for the single-drug TF-feature workflow. Tool availability and exact
labels depend on the server/version. The existing
[Galaxy ML workbench](https://galaxyproject.org/bare/eu/usegalaxy/ml/) lists
Pipeline Builder, Hyperparameter Search, Model Prediction and fitted-model
evaluation tools. The
[official regression tutorial](https://training.galaxyproject.org/training-material/topics/statistics/tutorials/regression_machinelearning/tutorial.html)
documents the pipeline/search/prediction pattern used here.

### Workflow outline

```mermaid
flowchart TD
  F[Author TF features: 475 cell lines] --> J[Join by sample_id]
  R[PRISM responses] --> D[Select drug and construct AUC target]
  D --> J
  J --> Q[Check unique IDs and numeric values]
  Q --> S[Split the combined table once]
  S --> TR[Training table]
  S --> TE[Test table]
  P[Pipeline: StandardScaler then Ridge] --> H[Training-only hyperparameter search]
  TR --> H
  H --> M[Fitted best pipeline]
  M --> PR[Predict test rows]
  TE --> PR
  PR --> E[Evaluate against test AUC]
  TE --> E
```

### G01 — Create a Galaxy history and choose the input route

Create a history named `PRISM_paclitaxel_TF_regression` and choose **one** route:

| Route | Uploads | Continue at |
|---|---|---|
| Ready-made pair | `features.tsv.gz` and `target.tsv` from the example above | G04 |
| Choose a drug in Galaxy | Full [TF activities](./data/ml_ready/tf_activity_author.tsv.gz) and [long responses](./data/ml_ready/responses_long.tsv.gz) | G02 |
| Start from original PRISM curves | Full TF activities and raw PRISM CSV | G03 |

Use **Upload**, decompress gzip when prompted, and set the resulting TSV
datatype to **tabular**. All input tables have one header row. The TF table
is already samples-in-rows: **do not transpose it or log-transform it again**.
For the full TF table, there are 475 data rows and 294 physical columns:
one `sample_id` plus 293 TF activities.

To import original files using Galaxy's Paste/Fetch upload option:

- PRISM curves: <https://ndownloader.figshare.com/files/20237739>
- Author TF CSV:
  <https://raw.githubusercontent.com/faren-f/FS4DRP/8172e773ee850fea16a131fe92b912f4becc6b0e/data/TF_gsea_PRISM.csv>

For the author CSV, use **CSV-to-tabular conversion**, not global comma
replacement. Its first header field is empty; if using this raw feature file,
use **Replace Text** to replace the leading empty header field with
`sample_id`, preserving the remaining 293 names. For an empty unquoted header,
match `^\t` and replace with `sample_id\t`; if the converter preserves `""`,
match `^""\t` instead. Apply no substitutions to data values. Verify that only
the header changed. Importing the already exported TF TSV avoids that header
repair and preserves the exact same activity values.

### G02 — Select one drug from the already aggregated long response table

**Existing tools: Query Tabular; optionally Filter and Cut.**

This is the simplest fully graphical drug-selection route. The long table
already has `sample_id`, `drug`, `AUC`; it contains only finite, observed
sample/drug responses after author-style aggregation.

In **Query Tabular**, add one table:

- Table name: `t1`.
- Input: `responses_long.tsv.gz`, decompressed to tabular.
- Do **not** use first-line column names; leave custom column names empty.
- Skip exactly **one** input line to remove the header.
- Use the default SQL column names `c1`, `c2`, `c3`.
- Include column names in the output, if that option is exposed.

```sql
SELECT c1 AS sample_id, c3 AS AUC
FROM t1
WHERE c2 = 'paclitaxel'
ORDER BY c1;
```

Rename the output `paclitaxel_target`. If the version does not write headers,
use an existing **Add Header / Add a line** text tool to prepend
`sample_id<TAB>AUC` exactly once. Alternatively, use **Filter** on the exact
drug name followed by **Cut** columns 1 and 3, preserving/repairing the header.
Do not use substring matching that could include another drug.

The output should contain **474 data rows and two columns**. Proceed to G04.

**Column-name rule:** the SQL above deliberately uses `c1`/`c2`/`c3`.
If you instead enable first-line names, use `sample_id`, `drug`, `AUC` in SQL
and do not also skip that header. Do not mix the two modes; that causes the
earlier `no such column: ...c1` errors.

### G03 — Alternative: construct the target from original PRISM records

**Existing tools: CSV-to-tabular conversion; Cut; Query Tabular.**

1. Upload the raw PRISM CSV and convert it with **CSV-to-tabular conversion**.
   The quoted commas in annotations require a real CSV parser.
2. Use **Cut**, retaining columns in this order:
   - original column 2: `depmap_id`;
   - original column 12: `name`;
   - original column 9: `auc`.
   Check these names against the uploaded header rather than assuming another
   release has the same order. The resulting three-column table is
   `sample ID | drug name | AUC`.
3. Add it to **Query Tabular** as `t1`, default `c1,c2,c3` names, header-name
   inference **off**, skip **one** line. Use:

```sql
SELECT trim(c1) AS sample_id,
       CASE
         WHEN SUM(CASE
           WHEN c3 IS NULL
             OR lower(trim(c3)) IN ('', 'na', 'nan', 'null', 'inf',
                                    '+inf', '-inf', 'infinity',
                                    '+infinity', '-infinity')
           THEN 1 ELSE 0 END) > 0
         THEN NULL
         ELSE AVG(CAST(c3 AS REAL))
       END AS AUC
FROM t1
WHERE c2 = 'paclitaxel'
  AND c1 IS NOT NULL
  AND lower(trim(c1)) NOT IN ('', 'na', 'nan', 'null')
GROUP BY trim(c1)
ORDER BY trim(c1);
```

4. Keep that output as `paclitaxel_target_all`, including missing targets.
   In a second **Query Tabular** step, select rows with `AUC IS NOT NULL`,
   saving the complementary missing-target rows as a separate output. For
   example, with first-line names enabled on this two-column result:

```sql
SELECT sample_id, AUC FROM t1 WHERE AUC IS NOT NULL ORDER BY sample_id;
```

   Use `IS NULL` for the complementary output. Some wrappers write NULL as an
   empty field and re-import it as text; in that case explicitly recognize
   empty/NA/NULL fields when filtering, or use G02 to avoid re-import ambiguity.
5. Continue at G04. This raw target can initially contain more cell lines than
   the expression cohort; the next ID join restricts it to the 475-cell source
   cohort and then to 474 usable paclitaxel samples.

**Why group this way?** It follows the released author's mean across all
sample/drug fits, including different screens. Do not prefer MTS010, delete
distinct fits, or add an STR/curve-quality cutoff in this reproduction branch.
Those would change the author's target construction. Also, do not remove
missing AUC records before grouping: the author code propagates a missing
member to a missing group mean rather than averaging only nonmissing members.

**Numeric-validation boundary:** the SQL example is for the pinned PRISM file
whose numeric AUC contents were checked during preparation. SQLite `CAST`
does not validate arbitrary user strings: malformed text can become zero.
For another/unverified input, explicitly validate numeric fields first, or
use the validated long-response input in G02. The query's missing-value
guards alone are not a general numeric validator.

### G04 — Join the features and the selected target by ID

**Existing tools: Join two Datasets; Cut; Datamash; Sort.**

1. Use **Join two Datasets**:
   - first dataset: TF features;
   - second dataset: selected target;
   - key: column 1 / `sample_id` in both;
   - retain matched rows for the modeling table;
   - preserve unmatched records separately if the tool offers that output.
2. If the join retains the second ID column, remove that duplicate with **Cut**.
   Keep just one `sample_id`, all 293 TF columns, and `AUC`.
3. Ensure exactly one header remains. Use the join's header option where
   available; otherwise preserve the input header separately and prepend the
   combined header using existing text tools. Never let a header become a
   numeric training row.
4. Check sample-ID counts using **Datamash**, grouping by `sample_id` and
   counting rows. Every ID must have count 1. Do not arbitrarily remove
   duplicate joined rows to conceal a many-to-many join.
5. Sort the complete combined table by sample ID, keeping the header separate
   or using a header-aware sort. Keep this stable order before splitting.

Expected modeling table: **474 data rows × 295 physical columns**:

```text
sample_id    TF_1    TF_2    ...    TF_293    AUC
```

The actual 293 TF names remain the supplied biological names, not renamed
`TF_1` etc.; the display above is schematic. The target is continuous AUC.
There is no sensitive/resistant cutoff and no binarization in this workflow.

### G05 — Check features/targets and create one paired split

**Existing tools: Datamash; Filter; Split Dataset / scikit-learn Train-test Split.**

1. Inspect the joined table: predictors and AUC must be numeric/finite, IDs
   unique and no target missing. The exported matrices have already been
   checked; do not zero-fill missing responses or silently coerce strings.
2. Split the **complete joined table once**, not X and y independently:
   - shuffle split, requested test size `0.2`;
   - shuffle enabled;
   - seed `42` recorded in the workflow;
   - no class-label stratification for this regression target.
3. Ensure the split tool recognizes the header and writes it once in both
   outputs. If the installed version is not header-aware, remove the first
   line before splitting and use an existing header/text tool to prepend the
   saved header to each result afterward. The header must not be sampled.
4. Rename outputs `train_table` and `test_table`. With scikit-learn's 20%
   split of 474 rows, expect **379 training and 95 test rows**. Verify that
   their IDs are disjoint and their union is the 474 joined IDs.

This is a row-based split for the paper's cell-line workflow, not a newly
introduced patient-grouped benchmark. It is also not a claim that seed 42 in
scikit-learn matches the authors' R sample indices.

### G06 — Build an unfitted preprocessing/regression pipeline

**Existing tool: Pipeline Builder (`sklearn_build_pipeline`).**

Create this estimator specification:

```text
StandardScaler → Ridge
```

- Preprocessing: `sklearn.preprocessing.StandardScaler`, default centering
  and scaling.
- Final estimator module/class: `sklearn.linear_model` / `Ridge`.
- Output its pipeline/model object and parameter list for SearchCV.
- Do not supply AUC or sample ID as predictors. No additional feature
  selection is required for the initial 293-TF model.

The scaler belongs **inside** the pipeline so it is fitted independently in
each CV training fold. Do not use a standalone preprocessing tool to scale
the entire table before splitting/tuning. If adding feature selection later,
that learned step must be inside the pipeline too.

### G07 — Tune the pipeline using only the training partition

**Existing tool: Hyperparameter Search (`sklearn_searchcv`).**

- Search scheme: GridSearchCV.
- Estimator: the **unfitted pipeline** from G06.
- Training feature dataset: `train_table`; header present.
- Predictors: all columns **excluding** `sample_id` and `AUC`.
  For the verified 295-column layout these are columns **2–294**.
- Target dataset: the same `train_table`; select `AUC` only (column **295**
  in that layout).
- Search the Ridge alpha parameter emitted by Pipeline Builder (for example
  `ridge__alpha`) over `[0.01, 0.1, 1, 10, 100]`.
- CV: 5-fold KFold; shuffle enabled; record seed 42.
- Selection metric: negative mean squared error, where exposed. A larger
  negative-MSE score corresponds to a smaller error. If your version exposes
  a different regression score, record the change rather than calling it the
  same selection criterion.
- Do not request another exclusive test holdout: `test_table` already exists.
- Save the **fitted best estimator** and the full CV-results table. Enable
  fit-error reporting during workflow development; investigate failed fits
  rather than silently accepting a partly failed parameter search.

Never connect `test_table` to this search's training, validation or target
inputs. Only training data choose hyperparameters.

### G08 — Predict and score held-out samples

**Existing tools: Model Prediction (`model_prediction`); Evaluate a Fitted
Model (`sklearn_fitted_model_eval`); regression performance plots.**

1. For prediction, use the fitted best pipeline from G07, not the unfitted
   G06 definition. Supply the test feature columns, in the same order as
   training: exclude both `sample_id` and test `AUC`. Use regression `predict`,
   not a probability operation. If column selection is not exposed by the
   prediction wrapper, use **Cut** to create an X-only test table first.
2. Use **Cut** to create the corresponding AUC-only test target table. Preserve
   row order; do not independently sort this target or the predictions.
3. Use **Evaluate a Fitted Model** with the test predictors/targets, or the
   installed regression scoring tool, to compute R², MSE/RMSE and MAE as exposed.
   With a fitted pipeline the scaler is applied without refitting.
4. If RMSE is not exposed, use **Compute** on MSE to obtain its square root.
5. For Pearson/Spearman if not exposed by the scoring wrapper, use
   **Paste two files side by side** to pair the AUC-only test table with the
   prediction-only table in their shared row order, then **Datamash** with
   the `ppearson` and `spearman` operations. Remove/declare the header as
   required by the installed version. Do not use row-number pairing if some
   prediction rows were dropped or reordered; reconcile IDs instead.
6. Use **Plot actual vs predicted curves and residual plots** for an optional
   visual check. Labels should say *observed/predicted PRISM AUC*.

Expected prediction count is **95** for this one split. Report regression
metrics, not classification accuracy or ROC AUC. Constant predictions have
undefined correlations; keep them undefined rather than substituting zero.

### G09 — Turn the history into a reusable Galaxy workflow

1. In the history menu, choose **Extract Workflow** (or create a workflow in
   the Workflow Editor and add the existing tools above).
2. Keep the chosen G01–G03 input route and G04–G08 steps. Exclude exploratory
   reruns and unrelated history datasets.
3. Expose workflow inputs for the TF feature dataset and response dataset,
   or the already prepared target pair. Parameterize the exact drug-selection
   condition/query and split seed where supported. Do not concatenate
   unchecked compound names into SQL; select exact catalog names.
4. Label the data edges: `joined`, `train_table`, `test_table`, `pipeline`,
   `best_fitted_pipeline`, `test_predictions`, `test_metrics`.
5. Mark outputs: the selected target, unmatched/missing records, joined table,
   train/test IDs, CV results, fitted model, predictions, metrics and plots.
6. Annotate predictor/target selections and expected row counts. Save the
   workflow and export its `.ga` file with tool versions recorded.
7. Test a new invocation on the same paclitaxel input before applying it to
   another drug. For a new drug, derive its nonmissing subset anew; do not
   reuse the paclitaxel 474-row filter.

### G10 — Repeated evaluation and what this does not reproduce exactly

The guide above gives a complete **single-split Galaxy regression workflow**.
It does not by itself reproduce every numerical result in the publication.
The paper reports 100 repeated 80/20 splits and mean Pearson correlation.
To extend the existing workflow without creating a tool:

1. Invoke it for 100 recorded split seeds (or use existing batch/collection
   invocation facilities if supported by your server). Keep tuning inside
   each repetition's training partition. Merely scoring one fitted model
   on 100 test subsets is not equivalent.
2. Use the same recorded outer split definitions when comparing feature sets
   or regressors. Substitute the corresponding feature table at G01, match
   the same sample IDs, and keep metadata/response columns out of X.
3. Collect the 100 held-out Pearson results with repetition/drug/method labels.
   Use existing **Concatenate** and **Datamash** tools to calculate mean and
   variability. Keep individual results, not just the highest score.
4. Repeat for the relevant drugs. A joint 1,448-output model is a different
   task, and ordinary multi-output estimators do not automatically handle
   the missing AUC entries in the wide matrix.

**Exact-reproduction boundary:** the released R Ridge helper uses `glmnet`
with alpha 0, lambda `seq(0.01, 5, by=0.1)`, and caret 5-fold CV repeated
five times. Those lambdas are **not** interchangeable with scikit-learn
Ridge alpha values. This guide's initial grid, RNG, inner splitter and
pipeline scaling are not a claim of byte-for-byte equivalence to that code.
The released source does not supply the original complete split/seed list,
and the dataset/labeling issues documented above remain unresolved.

The following are therefore separate from the GUI recipe:

| Operation | Existing-tool route / limitation |
|---|---|
| Select a drug, join TF features, split, tune and evaluate | G01–G09; no new tool needed |
| Obtain the supplied 293 TF / 14 pathway features | Upload author/exported tables; do not claim a new GSEA/PROGENy calculation |
| Recompute those exact activities from raw transcripts | Requires the matching original resources/software settings; use an existing Galaxy Jupyter/R interactive environment if available, not an invented ordinary tabular-tool equivalent |
| Rebuild original transcript/GENCODE matrices | Supplied preparation scripts can run in an existing interactive environment; full expression matrices exceed SQLite's usual 2,000-column limit, so do not import 21,408 gene columns into Query Tabular |
| Run exact author R model functions | Requires that R environment; an existing interactive tool can host it without a new wrapper, but no GUI-only equivalence is asserted |
| Reproduce all paper methods/results | Needs missing author intermediates/method details and resolution of the documented cohort/gene-label issues; not achieved just by invoking this workflow |

Basic regression in Galaxy is feasible. A missing installed wrapper can be
installed by a Galaxy administrator from its existing ToolShed repository;
that is not new-tool development. No training has been executed as part of
writing this guide.

### References for the existing tools

- [Galaxy ML workbench and tool names](https://galaxyproject.org/bare/eu/usegalaxy/ml/)
- [GTN regression pipeline, search and prediction tutorial](https://training.galaxyproject.org/training-material/topics/statistics/tutorials/regression_machinelearning/tutorial.html)
- [GTN data manipulation: Cut, Filter, Join, Sort and Datamash](https://training.galaxyproject.org/training-material/topics/data-science/tutorials/data-manipulation-olympics/tutorial.html)
- [GNU Datamash operations, including Pearson/Spearman](https://www.gnu.org/software/datamash/manual/datamash.pdf)

## Validation and data dictionary

See [validation.json](./data/ml_ready/validation.json),
[feature_catalog.tsv](./data/ml_ready/feature_catalog.tsv),
[sample_catalog.tsv](./data/ml_ready/sample_catalog.tsv),
[drug_catalog.tsv](./data/ml_ready/drug_catalog.tsv),
[data_dictionary.tsv](./data/ml_ready/data_dictionary.tsv), and
[preprocessing audit](./data/processed/audit.json).

Validation checks unique sample IDs/feature names, exact row alignment,
finite feature values, missing response preservation and table hashes. The
author supplied activities are not regenerated using a different method.
