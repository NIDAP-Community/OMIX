script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this test with Rscript tests/test-omix-deg-analysis.R")
}
module_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."))
source(file.path(module_root, "R", "OMIX_DEG_Analysis.R"))

# Keep every raw-count voom pass independent of changing limma defaults. This
# source-level guard complements the numerical assertions below and ensures a
# future added pass cannot silently omit the established smoothing policy.
raw_count_body <- paste(deparse(body(.omix_deg_analysis_raw_counts)), collapse = "\n")
count_matches <- function(pattern, fixed = FALSE) {
  matches <- gregexpr(pattern, raw_count_body, fixed = fixed, perl = !fixed)[[1L]]
  if (matches[[1L]] < 0L) 0L else length(matches)
}
stopifnot(
  identical(count_matches("limma::voom(", fixed = TRUE), 3L),
  identical(count_matches("(?<![[:alnum:]_.])span = 0\\.5"), 3L),
  identical(count_matches("adaptive.span = FALSE", fixed = TRUE), 3L)
)

make_unpaired_fixture <- function() {
  set.seed(42)
  sample_ids <- c("A1", "A2", "A3", "B1", "B2", "B3")
  counts <- matrix(stats::rpois(400L * length(sample_ids), lambda = 80), ncol = length(sample_ids))
  counts[seq_len(60L), sample_ids %in% c("B1", "B2", "B3")] <-
    counts[seq_len(60L), sample_ids %in% c("B1", "B2", "B3")] + 80
  colnames(counts) <- sample_ids
  list(
    dataset = data.frame(Gene = paste0("Gene", seq_len(nrow(counts))), counts, check.names = FALSE),
    metadata = data.frame(
      Sample = sample_ids,
      Condition = rep(c("A", "B"), each = 3L),
      Batch = c("Run1", "Run2", "Run1", "Run2", "Run1", "Run2"),
      stringsAsFactors = FALSE
    )
  )
}

fixture <- make_unpaired_fixture()
stopifnot(
  identical(
    .omix_deg_auto_batch_effect_columns(fixture$metadata, "raw_counts"),
    "Batch"
  ),
  identical(
    .omix_deg_auto_batch_effect_columns(
      fixture$metadata[, setdiff(names(fixture$metadata), "Batch"), drop = FALSE],
      "raw_counts"
    ),
    character()
  ),
  identical(
    .omix_deg_auto_batch_effect_columns(fixture$metadata, "harmony_mean_expression"),
    character()
  )
)
stopifnot(identical(
  names(formals(.omix_deg_normalization_profile)),
  "value"
))
profile_error <- tryCatch(
  .omix_deg_normalization_profile("not-a-profile"),
  error = conditionMessage
)
stopifnot(
  identical(
    profile_error,
    "normalization_method must be one of: TMM, Quantile, TMM + Quantile, TMM + Scale, TMM + Cyclic Loess, TMMwsp, RLE, Upper Quartile."
  )
)
unpaired <- omix_deg_analysis(
  Dataset = fixture$dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = "B-A",
  batch_effect_columns = "Batch",
  normalization_method = "TMM + Quantile"
)

stopifnot(all(c("GeneName", "B-A_logFC", "B-A_pval", "B-A_adjpval") %in% colnames(unpaired)))
stopifnot(identical(tail(colnames(unpaired), 6L), fixture$metadata$Sample))
stopifnot(identical(attr(unpaired, "omix_deg_run")$model_type, "linear"))
stopifnot(identical(attr(unpaired, "omix_deg_run")$expression_output, "batch_adjusted_voom"))
stopifnot(identical(attr(unpaired, "omix_deg_run")$normalization_method, "TMM + Quantile"))
stopifnot(identical(attr(unpaired, "omix_deg_run")$voom_scale_normalization, "quantile"))
stopifnot(identical(attr(unpaired, "omix_deg_run")$voom_trend_span, 0.5))
stopifnot(identical(attr(unpaired, "omix_deg_run")$voom_adaptive_span, FALSE))
stopifnot(isTRUE(all.equal(
  unname(unpaired[seq_len(3L), "B-A_logFC"]),
  c(0.354063273337131, 0.619013182016237, 0.313048750700965),
  tolerance = 1e-10
)))

# A blank contrast is safe only for the replicated binary design actually
# selected for the model. Its direction follows the deterministic group order.
inferred_unpaired <- omix_deg_analysis(
  Dataset = fixture$dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  batch_effect_columns = "Batch"
)
inferred_run <- attr(inferred_unpaired, "omix_deg_run")
stopifnot(
  "B-A_logFC" %in% names(inferred_unpaired),
  identical(inferred_run$requested_contrasts, character()),
  identical(inferred_run$resolved_contrasts, "B-A"),
  identical(inferred_run$contrast_source, "inferred"),
  identical(names(inferred_run$group_replicate_counts), c("A", "B")),
  identical(as.integer(inferred_run$group_replicate_counts), c(3L, 3L))
)

# Numeric group labels are mapped only inside the design. Public columns and
# provenance retain the natural 1-0 direction callers supplied or inferred.
numeric_metadata <- fixture$metadata
numeric_metadata$Condition <- rep(c("0", "1"), each = 3L)
numeric_groups <- omix_deg_analysis(
  Dataset = fixture$dataset,
  Metadata_Table = numeric_metadata,
  sample_names_column = "Sample",
  samples_to_include = numeric_metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = character(),
  batch_effect_columns = "Batch"
)
numeric_run <- attr(numeric_groups, "omix_deg_run")
stopifnot(
  "1-0_logFC" %in% names(numeric_groups),
  identical(numeric_run$resolved_contrasts, "1-0"),
  identical(numeric_run$group_label_mapping, structure(c("X1", "X0"), names = c("1", "0")))
)

# Explicit contrasts retain both their requested direction and order.
ordered_explicit <- omix_deg_analysis(
  Dataset = fixture$dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = c("A-B", "B-A"),
  batch_effect_columns = "Batch"
)
stopifnot(identical(attr(ordered_explicit, "omix_deg_run")$resolved_contrasts, c("A-B", "B-A")))
stopifnot(identical(grep("^[AB]-[AB]_FC$", names(ordered_explicit), value = TRUE), c("A-B_FC", "B-A_FC")))

# RSEM expected_count values are count-scale estimates and can be fractional.
# They must follow the raw-count edgeR/voom path without rounding or rejection.
rsem_expected_counts <- fixture$dataset
rsem_expected_counts[, fixture$metadata$Sample] <-
  rsem_expected_counts[, fixture$metadata$Sample] + 0.25
rsem <- omix_deg_analysis(
  Dataset = rsem_expected_counts,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = "B-A",
  batch_effect_columns = "Batch"
)
stopifnot(
  identical(attr(rsem, "omix_deg_run")$analysis_mode, "raw_counts"),
  nrow(rsem) > 0L,
  all(is.finite(rsem[["B-A_logFC"]]))
)

metadata_without_batch <- fixture$metadata[, setdiff(names(fixture$metadata), "Batch"), drop = FALSE]
unpaired_without_batch <- omix_deg_analysis(
  Dataset = fixture$dataset,
  Metadata_Table = metadata_without_batch,
  sample_names_column = "Sample",
  samples_to_include = metadata_without_batch$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = "B-A",
  batch_effect_columns = .omix_deg_auto_batch_effect_columns(
    metadata_without_batch,
    "raw_counts"
  )
)
stopifnot(
  identical(attr(unpaired_without_batch, "omix_deg_run")$modeled_covariates, character()),
  identical(attr(unpaired_without_batch, "omix_deg_run")$adjusted_columns, character())
)

explicit_missing_batch_error <- tryCatch(
  omix_deg_analysis(
    Dataset = fixture$dataset,
    Metadata_Table = metadata_without_batch,
    sample_names_column = "Sample",
    samples_to_include = metadata_without_batch$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = "B-A",
    batch_effect_columns = "Batch"
  ),
  error = conditionMessage
)
stopifnot(identical(
  explicit_missing_batch_error,
  "Metadata_Table is missing required column(s): Batch"
))

diagnostic_directory <- tempfile("omix-deg-normalization-diagnostics-")
diagnostic_run <- omix_deg_analysis(
  Dataset = fixture$dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = "B-A",
  normalization_diagnostics = TRUE,
  diagnostics_output_dir = diagnostic_directory
)
diagnostic_files <- attr(diagnostic_run, "omix_deg_run")$normalization_diagnostic_files
stopifnot(identical(basename(diagnostic_files), c(
  "normalization_boxplots.png",
  "normalization_densities.png",
  "voom_mean_variance.png"
)))
stopifnot(all(file.exists(diagnostic_files)))
unlink(diagnostic_directory, recursive = TRUE)

paired_metadata <- data.frame(
  Sample = c("D1_A", "D1_B", "D2_A", "D2_B", "D3_A", "D3_B"),
  Condition = rep(c("A", "B"), 3L),
  Donor = rep(paste0("D", 1:3), each = 2L),
  stringsAsFactors = FALSE
)
paired_counts <- fixture$dataset[, c("Gene", fixture$metadata$Sample), drop = FALSE]
colnames(paired_counts)[-1L] <- paired_metadata$Sample
paired <- omix_deg_analysis(
  Dataset = paired_counts,
  Metadata_Table = paired_metadata,
  sample_names_column = "Sample",
  samples_to_include = paired_metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = character(),
  donor_variable_column = "Donor"
)
stopifnot(identical(attr(paired, "omix_deg_run")$model_type, "repeated_measures"))
stopifnot(identical(attr(paired, "omix_deg_run")$contrast_source, "inferred"))
stopifnot(identical(attr(paired, "omix_deg_run")$expression_output, "batch_adjusted_voom"))
stopifnot(identical(attr(paired, "omix_deg_run")$voom_trend_span, 0.5))
stopifnot(identical(attr(paired, "omix_deg_run")$voom_adaptive_span, FALSE))
stopifnot(
  isTRUE(all.equal(
    attr(paired, "omix_deg_run")$consensus_correlation,
    0.0725579059798692,
    tolerance = 1e-10
  )),
  isTRUE(all.equal(
    unname(paired[seq_len(3L), "B-A_logFC"]),
    c(0.158256078264968, 0.398911280242121, 0.380364034530229),
    tolerance = 1e-10
  ))
)

duplicate_metadata <- rbind(paired_metadata, transform(paired_metadata[1L, , drop = FALSE], Sample = "D1_A_repeat"))
duplicate_counts <- cbind(paired_counts, D1_A_repeat = paired_counts[["D1_A"]])
duplicate_error <- tryCatch(
  omix_deg_analysis(
    Dataset = duplicate_counts,
    Metadata_Table = duplicate_metadata,
    sample_names_column = "Sample",
    samples_to_include = duplicate_metadata$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = "B-A",
    donor_variable_column = "Donor"
  ),
  error = conditionMessage
)
stopifnot(is.character(duplicate_error), grepl("Technical replicates detected", duplicate_error, fixed = TRUE))

under_replicated_metadata <- fixture$metadata[fixture$metadata$Sample %in% c("A1", "B1", "B2"), , drop = FALSE]
under_replicated_error <- tryCatch(
  omix_deg_analysis(
    Dataset = fixture$dataset[, c("Gene", under_replicated_metadata$Sample), drop = FALSE],
    Metadata_Table = under_replicated_metadata,
    sample_names_column = "Sample",
    samples_to_include = under_replicated_metadata$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = "B-A"
  ),
  error = conditionMessage
)
stopifnot(
  is.character(under_replicated_error),
  grepl("Each comparison group must contain at least two biological samples", under_replicated_error, fixed = TRUE)
)

under_replicated_inference_error <- tryCatch(
  omix_deg_analysis(
    Dataset = fixture$dataset[, c("Gene", under_replicated_metadata$Sample), drop = FALSE],
    Metadata_Table = under_replicated_metadata,
    sample_names_column = "Sample",
    samples_to_include = under_replicated_metadata$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = character()
  ),
  error = conditionMessage
)
stopifnot(
  is.character(under_replicated_inference_error),
  grepl("No contrast was supplied", under_replicated_inference_error, fixed = TRUE),
  grepl("A=1, B=2", under_replicated_inference_error, fixed = TRUE)
)

ambiguous_metadata <- fixture$metadata
ambiguous_metadata$Condition <- rep(c("A", "B", "C"), each = 2L)
ambiguous_inference_error <- tryCatch(
  omix_deg_analysis(
    Dataset = fixture$dataset,
    Metadata_Table = ambiguous_metadata,
    sample_names_column = "Sample",
    samples_to_include = ambiguous_metadata$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = character(),
    batch_effect_columns = "Batch"
  ),
  error = conditionMessage
)
stopifnot(
  is.character(ambiguous_inference_error),
  grepl("No contrast was supplied", ambiguous_inference_error, fixed = TRUE),
  grepl("A=2, B=2, C=2", ambiguous_inference_error, fixed = TRUE)
)

absent_group_error <- tryCatch(
  omix_deg_analysis(
    Dataset = fixture$dataset,
    Metadata_Table = fixture$metadata,
    sample_names_column = "Sample",
    samples_to_include = fixture$metadata$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = "Missing-A",
    batch_effect_columns = "Batch"
  ),
  error = conditionMessage
)
stopifnot(
  is.character(absent_group_error),
  grepl("Missing", absent_group_error, fixed = TRUE),
  grepl("Available groups: A, B", absent_group_error, fixed = TRUE)
)

continuous_dataset <- fixture$dataset
continuous_dataset[, fixture$metadata$Sample] <- log2(as.matrix(continuous_dataset[, fixture$metadata$Sample]) + 1)
continuous <- omix_deg_analysis(
  Dataset = continuous_dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = character(),
  analysis_mode = "harmony_mean_expression"
)
stopifnot(all(c("GeneName", "B-A_logFC", "B-A_pval", "B-A_adjpval") %in% colnames(continuous)))
stopifnot(identical(attr(continuous, "omix_deg_run")$analysis_mode, "harmony_mean_expression"))
stopifnot(identical(attr(continuous, "omix_deg_run")$normalization_method, "None"))
stopifnot(identical(attr(continuous, "omix_deg_run")$variance_model, "ebayes"))
stopifnot(identical(attr(continuous, "omix_deg_run")$contrast_source, "inferred"))
stopifnot(identical(attr(continuous, "omix_deg_run")$expression_output, "input_harmony_corrected_expression"))
stopifnot(identical(attr(continuous, "omix_deg_run")$adjusted_columns, character()))
continuous_batch_error <- tryCatch(
  omix_deg_analysis(
    Dataset = continuous_dataset,
    Metadata_Table = fixture$metadata,
    sample_names_column = "Sample",
    samples_to_include = fixture$metadata$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = "B-A",
    batch_effect_columns = "Batch",
    analysis_mode = "harmony_mean_expression"
  ),
  error = conditionMessage
)
stopifnot(grepl("second batch adjustment", continuous_batch_error, fixed = TRUE))

sct_continuous <- omix_deg_analysis(
  Dataset = continuous_dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = character(),
  analysis_mode = "sct_mean_expression"
)
stopifnot(identical(attr(sct_continuous, "omix_deg_run")$analysis_mode, "sct_mean_expression"))
stopifnot(identical(attr(sct_continuous, "omix_deg_run")$variance_model, "ebayes_trend"))
stopifnot(identical(attr(sct_continuous, "omix_deg_run")$input_matrix_type, "sctransform_mean_log2_expression"))
stopifnot(identical(attr(sct_continuous, "omix_deg_run")$expression_output, "input_sctransform_log2_expression"))
stopifnot(identical(attr(sct_continuous, "omix_deg_run")$contrast_source, "inferred"))
sct_with_batch_covariate <- omix_deg_analysis(
  Dataset = continuous_dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = character(),
  covariate_columns = "Batch",
  analysis_mode = "sct_mean_expression"
)
stopifnot(identical(attr(sct_with_batch_covariate, "omix_deg_run")$modeled_covariates, "Batch"))
sct_batch_error <- tryCatch(
  omix_deg_analysis(
    Dataset = continuous_dataset,
    Metadata_Table = fixture$metadata,
    sample_names_column = "Sample",
    samples_to_include = fixture$metadata$Sample,
    gene_names_column = "Gene",
    contrast_variable_columns = "Condition",
    contrasts = "B-A",
    batch_effect_columns = "Batch",
    analysis_mode = "sct_mean_expression"
  ),
  error = conditionMessage
)
stopifnot(grepl("covariate_columns", sct_batch_error, fixed = TRUE))

# The continuous DEG modes share the canonical Limma scientific contract:
# Harmony uses ordinary empirical Bayes, whereas SCTransform donor means use
# trend-aware empirical Bayes. The SCT statistics must therefore agree with
# the canonical Limma module for the same design and inputs.
source(file.path(
  dirname(module_root),
  "OMIX-Limma-Analysis",
  "R",
  "OMIX_Limma_Analysis.R"
))
limma_sct <- omix_limma_analysis(
  Dataset = continuous_dataset,
  Metadata_Table = fixture$metadata,
  sample_names_column = "Sample",
  samples_to_include = fixture$metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = "B-A",
  summarization_method = "mean",
  return_matrix = TRUE,
  input_kind = "log2_expression",
  variance_model = "ebayes_trend",
  input_data_type = "sctransform_mean_expression"
)
for (column in c("B-A_logFC", "B-A_tstat", "B-A_pval", "B-A_adjpval")) {
  stopifnot(isTRUE(all.equal(
    sct_continuous[[column]],
    limma_sct[[column]],
    tolerance = 1e-12,
    check.attributes = FALSE
  )))
}

paired_continuous_dataset <- paired_counts
paired_continuous_dataset[, paired_metadata$Sample] <- log2(
  as.matrix(paired_continuous_dataset[, paired_metadata$Sample]) + 1
)
deg_paired_sct <- omix_deg_analysis(
  Dataset = paired_continuous_dataset,
  Metadata_Table = paired_metadata,
  sample_names_column = "Sample",
  samples_to_include = paired_metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = "B-A",
  donor_variable_column = "Donor",
  analysis_mode = "sct_mean_expression"
)
limma_paired_sct <- omix_limma_analysis(
  Dataset = paired_continuous_dataset,
  Metadata_Table = paired_metadata,
  sample_names_column = "Sample",
  samples_to_include = paired_metadata$Sample,
  gene_names_column = "Gene",
  contrast_variable_columns = "Condition",
  contrasts = "B-A",
  donor_variable_column = "Donor",
  summarization_method = "mean",
  return_matrix = TRUE,
  input_kind = "log2_expression",
  variance_model = "ebayes_trend",
  input_data_type = "sctransform_mean_expression"
)
stopifnot(
  identical(attr(deg_paired_sct, "omix_deg_run")$model_type, "continuous_repeated_measures"),
  identical(attr(deg_paired_sct, "omix_deg_run")$variance_model, "ebayes_trend")
)
for (column in c("B-A_logFC", "B-A_tstat", "B-A_pval", "B-A_adjpval")) {
  stopifnot(isTRUE(all.equal(
    deg_paired_sct[[column]],
    limma_paired_sct[[column]],
    tolerance = 1e-12,
    check.attributes = FALSE
  )))
}

# --- Released whole-dataset normalization factors ------------------------------
# A subset analysed with the factors of the whole dataset must reproduce the
# whole-dataset voom log2CPM exactly; recomputing factors on the subset must not.
set.seed(7311)
release_samples <- paste0("R", 1:12)
release_counts <- matrix(stats::rnbinom(300L * 12L, mu = 120, size = 6), ncol = 12L,
                         dimnames = list(paste0("Gene", 1:300), release_samples))
release_counts[1:40, 7:12] <- release_counts[1:40, 7:12] * 3
release_counts[, c(2L, 9L)] <- release_counts[, c(2L, 9L)] * 2.5
release_dge <- edgeR::calcNormFactors(edgeR::DGEList(release_counts), method = "TMM")
release_factors <- data.frame(Sample = release_samples,
                              library_size = release_dge$samples$lib.size,
                              tmm_factor = release_dge$samples$norm.factors)
release_log_cpm <- limma::voom(release_dge, normalize.method = "none", span = 0.5, adaptive.span = FALSE)$E
release_dataset <- data.frame(Gene = rownames(release_counts), release_counts, check.names = FALSE)
release_metadata <- data.frame(
  Sample = release_samples,
  Condition = rep(c("A", "B"), each = 6L),
  Donor = paste0("D", rep(1:6, times = 2L)),
  Integrity = c(70, 65, 72, 68, 71, 66, 60, 74, 63, 69, 67, 73),
  Site = rep(c("S1", "S2", "S3"), times = 4L),
  stringsAsFactors = FALSE
)
subset_samples <- c("R1", "R2", "R3", "R4", "R7", "R8", "R9", "R10")
run_release <- function(...) {
  omix_deg_analysis(
    Dataset = release_dataset, Metadata_Table = release_metadata, sample_names_column = "Sample",
    samples_to_include = subset_samples, gene_names_column = "Gene",
    contrast_variable_columns = "Condition", contrasts = "B-A",
    return_batch_corrected_values = FALSE, ...
  )
}
with_factors <- run_release(normalization_factors = release_factors)
recomputed <- run_release(filter_low_expression = FALSE)
stopifnot(
  isTRUE(all.equal(as.matrix(with_factors[, subset_samples]), release_log_cpm[, subset_samples],
                   tolerance = 1e-12, check.attributes = FALSE)),
  max(abs(as.matrix(recomputed[, subset_samples]) - release_log_cpm[, subset_samples])) > 1e-6,
  identical(attr(with_factors, "omix_deg_run")$normalization_factor_source, "supplied"),
  identical(attr(with_factors, "omix_deg_run")$library_size_normalization, "supplied_TMM_factors"),
  identical(attr(recomputed, "omix_deg_run")$normalization_factor_source, "computed_on_selected_samples"),
  identical(attr(with_factors, "omix_deg_run")$genes_modelled, nrow(release_counts))
)
# norm_factor is accepted as well as tmm_factor
alias_factors <- release_factors
names(alias_factors)[names(alias_factors) == "tmm_factor"] <- "norm_factor"
stopifnot(isTRUE(all.equal(run_release(normalization_factors = alias_factors)[["B-A_tstat"]],
                           with_factors[["B-A_tstat"]], tolerance = 1e-12)))

# The IODC release column name sample_name is accepted as the identifier.
release_style <- release_factors
names(release_style)[names(release_style) == "Sample"] <- "sample_name"
stopifnot(isTRUE(all.equal(run_release(normalization_factors = release_style)[["B-A_tstat"]],
                           with_factors[["B-A_tstat"]], tolerance = 1e-12)))

expect_error_text <- function(expr, text) {
  message_text <- tryCatch({ force(expr); "" }, error = conditionMessage)
  if (!grepl(text, message_text, fixed = TRUE)) {
    stop("Expected an error containing '", text, "', got: '", message_text, "'")
  }
}
expect_error_text(run_release(normalization_factors = release_factors, filter_low_expression = TRUE),
                  "set filter_low_expression = FALSE")
expect_error_text(run_release(normalization_factors = release_factors[-1L, ]), "no entry for sample(s): R1")
unkeyed <- release_factors; names(unkeyed)[names(unkeyed) == "Sample"] <- "id"
expect_error_text(run_release(normalization_factors = unkeyed), "normalization_factors is missing column(s): Sample")
bad_library <- release_factors; bad_library$library_size[3L] <- bad_library$library_size[3L] + 1000
expect_error_text(run_release(normalization_factors = bad_library), "differs from the count column sum")
expect_error_text(run_release(normalization_factors = release_factors, normalization_method = "TMM + Quantile"),
                  "only be used with normalization_method = 'TMM'")

# --- Blocked paired design ------------------------------------------------------
blocked <- run_release(normalization_factors = release_factors, donor_variable_column = "Donor",
                       paired_design = "blocked")
# Reference: the classical paired model ~ donor + group, contrast as a coefficient.
subset_meta <- release_metadata[match(subset_samples, release_metadata$Sample), ]
reference_design <- stats::model.matrix(~ factor(subset_meta$Donor) + factor(subset_meta$Condition, levels = c("A", "B")))
reference_dge <- suppressWarnings(edgeR::DGEList(release_counts[, subset_samples],
  lib.size = release_factors$library_size[match(subset_samples, release_samples)],
  norm.factors = release_factors$tmm_factor[match(subset_samples, release_samples)]))
reference_fit <- limma::eBayes(limma::lmFit(
  limma::voom(reference_dge, reference_design, normalize.method = "none", span = 0.5, adaptive.span = FALSE),
  reference_design))
reference_table <- limma::topTable(reference_fit, coef = ncol(reference_design), number = Inf, sort.by = "none")
stopifnot(
  identical(attr(blocked, "omix_deg_run")$model_type, "paired_blocked"),
  identical(attr(blocked, "omix_deg_run")$paired_design, "blocked"),
  is.null(attr(blocked, "omix_deg_run")$consensus_correlation),
  isTRUE(all.equal(blocked[["B-A_logFC"]], reference_table$logFC, tolerance = 1e-10)),
  isTRUE(all.equal(blocked[["B-A_tstat"]], reference_table$t, tolerance = 1e-10)),
  isTRUE(all.equal(blocked[["B-A_adjpval"]], reference_table$adj.P.Val, tolerance = 1e-10)),
  identical(attr(blocked, "omix_deg_run")$contrast_estimation, "refit_per_contrast"),
  identical(attr(with_factors, "omix_deg_run")$contrast_estimation, "contrasts_fit")
)
expect_error_text(run_release(normalization_factors = release_factors, paired_design = "blocked"),
                  "requires donor_variable_column")

# --- Numeric covariates ----------------------------------------------------------
numeric_cov <- run_release(normalization_factors = release_factors, covariate_columns = "Integrity",
                           numeric_covariate_columns = "Integrity")
factor_cov <- run_release(normalization_factors = release_factors, covariate_columns = "Site")
numeric_design <- stats::model.matrix(~ as.numeric(scale(subset_meta$Integrity)) + factor(subset_meta$Condition, levels = c("A", "B")))
numeric_reference <- limma::topTable(limma::eBayes(limma::lmFit(
  limma::voom(reference_dge, numeric_design, normalize.method = "none", span = 0.5, adaptive.span = FALSE),
  numeric_design)), coef = ncol(numeric_design), number = Inf, sort.by = "none")
stopifnot(
  isTRUE(all.equal(numeric_cov[["B-A_tstat"]], numeric_reference$t, tolerance = 1e-10)),
  identical(attr(numeric_cov, "omix_deg_run")$numeric_covariates, "Integrity"),
  !isTRUE(all.equal(numeric_cov[["B-A_tstat"]], with_factors[["B-A_tstat"]])),
  identical(attr(factor_cov, "omix_deg_run")$modeled_covariates, "Site")
)
# A numeric covariate triggers an exact refit, which must retain the donor
# correlation estimated by the two-pass repeated-measures voom workflow.
numeric_repeated <- run_release(normalization_factors = release_factors,
  donor_variable_column = "Donor", covariate_columns = "Integrity",
  numeric_covariate_columns = "Integrity")
repeated_design <- cbind(A = as.numeric(subset_meta$Condition == "A"),
                         B = as.numeric(subset_meta$Condition == "B"),
                         covariate_1 = as.numeric(scale(subset_meta$Integrity)))
repeated_donor <- factor(subset_meta$Donor)
first_voom <- limma::voom(reference_dge, repeated_design, normalize.method = "none",
                          span = 0.5, adaptive.span = FALSE)
first_corr <- limma::duplicateCorrelation(first_voom, repeated_design, block = repeated_donor)$consensus.correlation
second_voom <- limma::voom(reference_dge, repeated_design, normalize.method = "none",
                           block = repeated_donor, correlation = first_corr,
                           span = 0.5, adaptive.span = FALSE)
second_corr <- limma::duplicateCorrelation(second_voom, repeated_design, block = repeated_donor)$consensus.correlation
contrast <- limma::makeContrasts(`B-A` = B - A, levels = repeated_design)
repeated_refit_design <- limma::contrastAsCoef(repeated_design, contrast[, 1L], first = TRUE)$design
repeated_ref <- limma::topTable(limma::eBayes(limma::lmFit(second_voom, repeated_refit_design,
                           block = repeated_donor, correlation = second_corr)),
                           coef = 1L, number = Inf, sort.by = "none")
unblocked_ref <- limma::topTable(limma::eBayes(limma::lmFit(second_voom, repeated_refit_design)),
                                coef = 1L, number = Inf, sort.by = "none")
stopifnot(isTRUE(all.equal(numeric_repeated[["B-A_logFC"]], repeated_ref$logFC, tolerance = 1e-10)),
          isTRUE(all.equal(numeric_repeated[["B-A_tstat"]], repeated_ref$t, tolerance = 1e-10)),
          isTRUE(all.equal(numeric_repeated[["B-A_pval"]], repeated_ref$P.Value, tolerance = 1e-10)),
          isTRUE(all.equal(numeric_repeated[["B-A_adjpval"]], repeated_ref$adj.P.Val, tolerance = 1e-10)),
          max(abs(repeated_ref$t - unblocked_ref$t)) > 1e-4)

# Exercise the same repeated-measures case through the public CLI.
cli_fixture_dir <- tempfile("omix-deg-donor-numeric-")
dir.create(cli_fixture_dir)
cli_counts <- file.path(cli_fixture_dir, "counts.csv")
cli_metadata <- file.path(cli_fixture_dir, "metadata.csv")
cli_factors <- file.path(cli_fixture_dir, "factors.csv")
cli_output <- file.path(cli_fixture_dir, "output")
utils::write.csv(release_dataset, cli_counts, row.names = FALSE)
utils::write.csv(release_metadata, cli_metadata, row.names = FALSE)
utils::write.csv(release_factors, cli_factors, row.names = FALSE)
cli_log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
  args = c(file.path(module_root, "scripts", "run_deg_analysis.R"),
           "--counts", shQuote(cli_counts), "--metadata", shQuote(cli_metadata),
           "--gene_names_column", "Gene", "--contrast_variable_columns", "Condition",
           "--samples_to_include", paste(subset_samples, collapse = ","),
           "--contrasts", "B-A", "--donor_variable_column", "Donor",
           "--covariate_columns", "Integrity", "--numeric_covariate_columns", "Integrity",
           "--normalization_factors", shQuote(cli_factors), "--return_batch_corrected_values", "false",
           "--write_normalization_diagnostics", "false", "--output_dir", shQuote(cli_output)),
  stdout = TRUE, stderr = TRUE))
cli_status <- attr(cli_log, "status")
if (!is.null(cli_status) && cli_status != 0L) stop(paste(cli_log, collapse = "\n"))
cli_result <- utils::read.csv(file.path(cli_output, "DEG_Analysis.csv"), check.names = FALSE)
stopifnot(isTRUE(all.equal(cli_result[["B-A_tstat"]], repeated_ref$t, tolerance = 1e-10)),
          isTRUE(all.equal(cli_result[["B-A_adjpval"]], repeated_ref$adj.P.Val, tolerance = 1e-10)))
unlink(cli_fixture_dir, recursive = TRUE)
expect_error_text(run_release(normalization_factors = release_factors, numeric_covariate_columns = "Integrity"),
                  "must also be listed in covariate_columns")
expect_error_text(run_release(normalization_factors = release_factors, covariate_columns = "Site",
                              numeric_covariate_columns = "Site"), "contains non-numeric values")
# A donor-level covariate is confounded with a blocked donor term.
release_metadata$DonorAge <- c(50, 61, 47, 58, 66, 53)[as.integer(sub("D", "", release_metadata$Donor))]
expect_error_text(run_release(normalization_factors = release_factors, donor_variable_column = "Donor",
                              paired_design = "blocked", covariate_columns = "DonorAge",
                              numeric_covariate_columns = "DonorAge"),
                  "cannot be used with a blocked paired design")

# The new options are raw-count only.
expect_error_text(omix_deg_analysis(
  Dataset = paired_continuous_dataset, Metadata_Table = paired_metadata, sample_names_column = "Sample",
  samples_to_include = paired_metadata$Sample, gene_names_column = "Gene",
  contrast_variable_columns = "Condition", contrasts = "B-A", analysis_mode = "sct_mean_expression",
  normalization_factors = release_factors), "apply only to analysis_mode = 'raw_counts'")

# --- Whole supplied matrix normalization -----------------------------------------
# normalization_scope = "supplied_matrix" filters and normalizes every column of
# Dataset first; a subset must then equal the whole-matrix voom log2CPM, and the
# same factors must give the same result as passing them as normalization_factors.
whole_keep <- rowSums(edgeR::cpm(release_counts) > 0.1) >= 3L
whole_dge <- edgeR::calcNormFactors(edgeR::DGEList(release_counts[whole_keep, ]), method = "TMM")
whole_log_cpm <- limma::voom(whole_dge, normalize.method = "none", span = 0.5, adaptive.span = FALSE)$E
whole <- run_release(normalization_scope = "supplied_matrix")
stopifnot(
  isTRUE(all.equal(as.matrix(whole[, subset_samples]), whole_log_cpm[, subset_samples],
                   tolerance = 1e-12, check.attributes = FALSE)),
  identical(attr(whole, "omix_deg_run")$normalization_factor_source, "computed_on_supplied_matrix"),
  identical(attr(whole, "omix_deg_run")$normalization_scope, "supplied_matrix"),
  identical(attr(whole, "omix_deg_run")$whole_matrix_normalization$samples, ncol(release_counts)),
  identical(attr(whole, "omix_deg_run")$whole_matrix_normalization$genes_kept, sum(whole_keep)),
  identical(attr(whole, "omix_deg_run")$genes_modelled, sum(whole_keep))
)
# Equal to supplying the whole-matrix factors (no filtering removed genes here)
stopifnot(sum(whole_keep) == nrow(release_counts),
          isTRUE(all.equal(whole[["B-A_tstat"]], with_factors[["B-A_tstat"]], tolerance = 1e-12)))
# A stricter whole-matrix filter removes genes for every comparison alike
release_cpm <- edgeR::cpm(release_counts)
strict_threshold <- unname(stats::quantile(release_cpm, 0.6))
strict <- run_release(normalization_scope = "supplied_matrix", whole_matrix_cpm_threshold = strict_threshold,
                      whole_matrix_min_samples = 6L)
strict_keep <- rowSums(release_cpm > strict_threshold) >= 6L
stopifnot(identical(attr(strict, "omix_deg_run")$genes_modelled, sum(strict_keep)),
          sum(strict_keep) < nrow(release_counts), sum(strict_keep) > 0L,
          setequal(strict$GeneName, rownames(release_counts)[strict_keep]))
# Default scope is unchanged
stopifnot(identical(attr(recomputed, "omix_deg_run")$normalization_scope, "selected_samples"))
expect_error_text(run_release(normalization_scope = "supplied_matrix", filter_low_expression = TRUE),
                  "set filter_low_expression = FALSE")
expect_error_text(run_release(normalization_scope = "supplied_matrix", normalization_factors = release_factors),
                  "not both")
expect_error_text(run_release(normalization_scope = "supplied_matrix", normalization_method = "TMM + Quantile"),
                  "supports library-size profiles only")
expect_error_text(run_release(normalization_scope = "supplied_matrix", whole_matrix_min_samples = 1.5),
                  "whole_matrix_min_samples must be one positive whole number")
expect_error_text(run_release(normalization_scope = "supplied_matrix", whole_matrix_min_samples = 0),
                  "use low_count_filter = 'none'")
# Pre-filtered counts: low_count_filter = "none" keeps every gene; with the
# strict rule applied first, it reproduces the strict result exactly.
prefiltered_dataset <- release_dataset[strict_keep, ]
prefiltered <- omix_deg_analysis(
  Dataset = prefiltered_dataset, Metadata_Table = release_metadata, sample_names_column = "Sample",
  samples_to_include = subset_samples, gene_names_column = "Gene", contrast_variable_columns = "Condition",
  contrasts = "B-A", return_batch_corrected_values = FALSE,
  normalization_scope = "supplied_matrix", low_count_filter = "none")
stopifnot(
  identical(attr(prefiltered, "omix_deg_run")$genes_modelled, sum(strict_keep)),
  identical(attr(prefiltered, "omix_deg_run")$whole_matrix_normalization$low_count_filter, "none"),
  identical(attr(strict, "omix_deg_run")$whole_matrix_normalization$low_count_filter, "cpm")
)
# Re-applying the same CPM rule to already-filtered counts changes nothing.
refiltered <- omix_deg_analysis(
  Dataset = release_dataset[whole_keep, ], Metadata_Table = release_metadata, sample_names_column = "Sample",
  samples_to_include = subset_samples, gene_names_column = "Gene", contrast_variable_columns = "Condition",
  contrasts = "B-A", return_batch_corrected_values = FALSE,
  normalization_scope = "supplied_matrix", low_count_filter = "cpm")
stopifnot(isTRUE(all.equal(refiltered[["B-A_tstat"]], whole[["B-A_tstat"]], tolerance = 1e-12)))
paired_whole <- run_release(normalization_scope = "supplied_matrix", donor_variable_column = "Donor",
                            paired_design = "blocked")
stopifnot(identical(attr(paired_whole, "omix_deg_run")$model_type, "paired_blocked"),
          isTRUE(all.equal(paired_whole[["B-A_tstat"]], blocked[["B-A_tstat"]], tolerance = 1e-12)))

# --- Duplicate gene IDs -----------------------------------------------------------
# Both new modes require summed counts: sum works and matches pre-summed input;
# mean and max are rejected with a message naming the setting.
duplicate_genes <- rownames(release_counts)
duplicate_genes[c(2L, 50L, 120L)] <- "DUP"
duplicate_dataset <- data.frame(Gene = duplicate_genes, release_counts, check.names = FALSE)
summed_counts <- rowsum(release_counts, duplicate_genes, reorder = FALSE)
summed_dataset <- data.frame(Gene = rownames(summed_counts), summed_counts, check.names = FALSE)
summed_dge <- edgeR::calcNormFactors(edgeR::DGEList(summed_counts), method = "TMM")
summed_factors <- data.frame(Sample = colnames(summed_counts), library_size = summed_dge$samples$lib.size,
                             tmm_factor = summed_dge$samples$norm.factors)
run_duplicates <- function(dataset, ...) {
  omix_deg_analysis(
    Dataset = dataset, Metadata_Table = release_metadata, sample_names_column = "Sample",
    samples_to_include = subset_samples, gene_names_column = "Gene",
    contrast_variable_columns = "Condition", contrasts = "B-A",
    return_batch_corrected_values = FALSE, ...
  )
}
by_gene <- function(result) result[order(result$GeneName), "B-A_tstat"]
stopifnot(
  isTRUE(all.equal(by_gene(run_duplicates(duplicate_dataset, normalization_scope = "supplied_matrix")),
                   by_gene(run_duplicates(summed_dataset, normalization_scope = "supplied_matrix")),
                   tolerance = 1e-12)),
  isTRUE(all.equal(by_gene(run_duplicates(duplicate_dataset, normalization_factors = summed_factors)),
                   by_gene(run_duplicates(summed_dataset, normalization_factors = summed_factors)),
                   tolerance = 1e-12))
)
for (method in c("mean", "max")) {
  expect_error_text(run_duplicates(duplicate_dataset, normalization_factors = summed_factors,
                                   summarization_method = method),
                    "normalization_factors requires summarization_method = 'sum'")
  expect_error_text(run_duplicates(duplicate_dataset, normalization_scope = "supplied_matrix",
                                   summarization_method = method),
                    "normalization_scope = 'supplied_matrix' requires summarization_method = 'sum'")
}
# The established selected-samples path still accepts mean and max.
stopifnot(nrow(run_duplicates(duplicate_dataset, filter_low_expression = FALSE, summarization_method = "mean")) ==
            nrow(summed_counts))

message("OMIX DEG released-normalization, whole-matrix, blocked-pairing, and numeric-covariate tests passed")
message("OMIX DEG raw-count, Harmony-mean, and SCTransform-mean model tests passed")
