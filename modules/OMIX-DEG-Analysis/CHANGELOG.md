# Changelog

## Unreleased

- Omit a constant Batch column from automatic raw-count batch selection;
  explicit batch requests remain subject to model validation. Compatible fix in
  module version 1.1.2; interface version 3 is unchanged.

- Fix exact per-contrast refits for raw-count analyses that combine numeric
  covariates with duplicate-correlation donor blocking: retain the donor block
  and consensus correlation when fitting each contrast. This corrects fitted
  statistics for that combination; module version 1.1.1, interface 3.

- Added three optional raw-count parameters, so a selected subset can be
  analysed with the normalization of a released whole dataset:
  `normalization_factors` (`--normalization_factors`) applies supplied library
  sizes and TMM factors instead of `calcNormFactors()` on the selected samples;
  each library size must equal its count column sum, the profile must be `TMM`,
  and low-expression filtering stays off. `paired_design = "blocked"`
  (`--paired_design blocked`) models `donor_variable_column` as a fixed effect
  (classical paired design) instead of `duplicateCorrelation`.
  `numeric_covariate_columns` (`--numeric_covariate_columns`) models listed
  covariates as centred, scaled numbers. With a blocked donor or a numeric
  covariate each contrast is refit as a model coefficient, because
  `contrasts.fit()` standard errors are approximate for those non-orthogonal
  voom designs. The run summary records the factor source, paired design,
  numeric covariates and contrast estimation. Defaults and results without
  these options are unchanged (verified byte-identical to 1.0.0 on fixtures).
  `normalization_scope = "supplied_matrix"` (`--normalization_scope`) filters
  low-count genes and computes normalization factors on every sample column of
  the count table, then selects the compared samples, so results do not depend
  on which samples a comparison uses. The caller declares the matrix state with
  `low_count_filter` (`--low_count_filter`): `cpm` (default) applies CPM >
  `whole_matrix_cpm_threshold` in at least `whole_matrix_min_samples` samples
  (defaults 0.1 and 3) for unfiltered counts; `none` keeps every gene for counts
  filtered upstream. Low-expression filtering on the compared samples must stay
  off in this mode. Both new normalization modes require
  `summarization_method = "sum"`, because library sizes and released factors are
  defined on summed counts. The run summary records the scope, filter and gene counts.
  Backward-compatible minor version 1.1.0; interface version 3 unchanged.

- Breaking default update: `--contrasts` is now blank by default rather than
  `B-A`. DEG infers a deterministic comparison only when the selected model
  data contain exactly two groups with at least two biological samples each;
  otherwise it reports group replicate counts and requires an explicit
  direction. Explicit contrast direction and order are unchanged. Run
  provenance now records requested and resolved contrasts, their source,
  original-to-model group-label mapping, and group replicate counts. Numeric
  labels retain their original values in output columns. This advances the
  module to 1.0.0 and interface version 3.

- Corrected the continuous-expression variance model: Harmony-corrected donor
  means retain ordinary empirical Bayes, while SCTransform donor means now use
  trend-aware empirical Bayes to match canonical OMIX Limma Analysis. The run
  summary records the resolved variance model. This compatible scientific bug
  fix advances the module to `0.4.3`; interface version `2` is unchanged.
- Fixed every raw-count voom smoothing pass at `span = 0.5` with
  `adaptive.span = FALSE`, preserving the behavior of the published runtime
  when newer limma releases enable adaptive span selection by default. The
  run summary now records both settings. This is a compatible scientific
  reproducibility fix in module version 0.4.2; interface version 2 is
  unchanged and no new public parameter is exposed.
- Completed the machine-readable CLI contract with explicit public, advanced,
  and internal classifications, including the existing sample-selection and
  output-directory controls. This does not change DEG behavior or defaults.

## 0.4.1

- Made the raw-count CLI's automatic batch selection conditional on the
  metadata actually containing a `Batch` column. Complete pseudobulk bundles
  without technical-batch metadata now run without a batch term, while an
  explicitly requested missing batch column still produces an error.

## 0.4.0 - 2026-09-18

- Added sct_mean_expression for log2-scale donor means derived from Seurat
  SCT/data. It fits limma directly and rejects TMM, voom, count filtering, and
  downstream batch-effect removal.
- SCTransform corrects technical depth but does not imply that technical batch
  has been handled. An unhandled batch can be modelled through
  covariate_columns; it is not silently removed from the returned expression.

## 0.3.0 - 2026-09-17

- Added the explicit `harmony_mean_expression` analysis mode for declared
  Harmony-corrected donor-level mean expression. It fits limma directly and
  rejects TMM, voom, count filtering, and a second technical-batch adjustment.
- Added optional `Pseudobulk_Manifest.dcf` validation so an upstream donor-level
  matrix can only enter its compatible DEG path.
- Preserved the existing `raw_counts` edgeR TMM plus limma-voom behavior as the
  default path. This is a backward-compatible scientific capability expansion;
  interface version remains 2.

## 0.2.0 - 2026-09-16

- Standardized the first `DEG_Analysis.csv` column as `GeneName` regardless of
  the caller's input feature-column label. This is an interface-version 2
  change for downstream tools.

## 0.1.5 - 2026-09-02

- Reordered the normalization guidance and public interface to recommend TMM,
  then Quantile, then TMM + Quantile, before the remaining specialist
  profiles.

## 0.1.4 - 2026-09-02

- Export `Sample_Metadata.csv` beside `DEG_Analysis.csv`, restricted and
  ordered to the sample-expression columns present in the DEG result. The two
  files form one portable downstream data bundle.

## 0.1.3 - 2026-08-27

- Restored the saved voom mean-variance trend diagnostic alongside the
  normalization boxplot and density diagnostics.

## 0.1.2 - 2026-08-26

- Reject under-replicated comparison groups before fitting limma-voom, with a
  clear message that cells are not biological DEG replicates.
- Added a reproducible, ignored Kang IFN-beta PBMC pseudobulk fixture generator
  for local paired-design integration checks.
- Documented the optional `OmixSeurat` bridge for SeuratObject-based raw-count
  pseudobulk conversion.

## 0.1.1 - 2026-08-25

- Added combined edgeR-plus-voom normalization profiles, including TMM,
  TMM + Scale, TMM + Quantile, and TMM + Cyclic Loess.
- Added opt-in normalization diagnostics to the scientific function and
  default diagnostic PNG outputs to the CLI and deployment adapter.

## 0.1.0 - 2026-08-25

- Added the initial portable raw-count DEG module.
- Added explicit table and optional MOSuite MOO command-line inputs.
- Added design-aware filtering, TMM normalization, limma-voom modelling, and
  repeated-measures support from the reviewed DEG implementation.
