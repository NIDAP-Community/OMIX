#!/usr/bin/env Rscript

# Platform-neutral command-line entry point for OMIX DEG Analysis.

suppressPackageStartupMessages(library(optparse))

script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Could not determine the location of scripts/run_deg_analysis.R")
}
module_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_argument)), ".."))
source(file.path(module_root, "R", "OMIX_DEG_Analysis.R"))

split_csv <- function(value) {
  if (is.null(value) || !nzchar(trimws(value))) return(character())
  trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
}

as_logical <- function(value, argument) {
  normalized <- tolower(trimws(value))
  if (normalized %in% c("true", "t", "1", "yes")) return(TRUE)
  if (normalized %in% c("false", "f", "0", "no")) return(FALSE)
  stop("--", argument, " must be true or false.")
}

as_auto_logical <- function(value, argument) {
  if (is.null(value) || !nzchar(trimws(value)) || identical(tolower(trimws(value)), "auto")) {
    return(NULL)
  }
  as_logical(value, argument)
}

read_tabular_input <- function(path) {
  extension <- tolower(tools::file_ext(path))
  if (extension == "rds") {
    object <- readRDS(path)
    if (is.matrix(object)) return(as.data.frame(object, check.names = FALSE))
    if (is.data.frame(object)) return(object)
    stop("RDS table input must contain a data frame or matrix: ", path)
  }
  if (extension == "csv") return(utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE))
  if (extension %in% c("tsv", "txt")) return(utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE))
  stop("Unsupported table input extension for ", path, ". Use CSV, TSV, TXT, or RDS.")
}

required_path <- function(path, label) {
  if (!nzchar(path)) stop("--", label, " is required for table input.")
  if (!file.exists(path)) stop(label, " file does not exist: ", path)
  normalizePath(path, mustWork = TRUE)
}

read_pseudobulk_manifest <- function(path, analysis_mode) {
  if (!nzchar(path)) return(NULL)
  manifest_path <- required_path(path, "pseudobulk_manifest")
  manifest <- tryCatch(
    base::read.dcf(manifest_path),
    error = function(error) stop("Could not read pseudobulk manifest: ", conditionMessage(error))
  )
  if (nrow(manifest) != 1L || !"matrix_type" %in% colnames(manifest)) {
    stop("Pseudobulk manifest must contain exactly one record with matrix_type.")
  }
  expected_matrix_type <- switch(
    analysis_mode,
    raw_counts = "raw_integer_counts",
    harmony_mean_expression = "harmony_corrected_mean_expression",
    sct_mean_expression = "sctransform_mean_log2_expression"
  )
  if (!identical(unname(manifest[1L, "matrix_type"]), expected_matrix_type)) {
    stop(
      "Pseudobulk manifest matrix_type is '", manifest[1L, "matrix_type"],
      "' but --analysis_mode ", analysis_mode,
      " requires '", expected_matrix_type, "'."
    )
  }
  list(path = manifest_path, values = as.list(manifest[1L, , drop = TRUE]))
}

option_list <- list(
  make_option("--input_type", type = "character", default = "table", help = "table or moo [default: %default]"),
  make_option("--counts", type = "character", default = "", help = "Raw-count, Harmony-mean, or SCTransform-mean expression table for table input, according to --analysis_mode"),
  make_option("--metadata", type = "character", default = "", help = "Sample metadata table for table input"),
  make_option("--moo", type = "character", default = "", help = "MOSuite multiOmicDataSet RDS for MOO input"),
  make_option("--pseudobulk_manifest", type = "character", default = "", help = "Optional Pseudobulk_Manifest.dcf written by OMIX-Seurat-Pseudobulk"),
  make_option("--analysis_mode", type = "character", default = "raw_counts", help = "raw_counts, harmony_mean_expression, or sct_mean_expression [default: %default]"),
  make_option("--gene_names_column", type = "character", default = "GeneName"),
  make_option("--sample_names_column", type = "character", default = "Sample"),
  make_option("--samples_to_include", type = "character", default = ""),
  make_option("--contrast_variable_columns", type = "character", default = "Group"),
  make_option("--contrasts", type = "character", default = "", help = "Optional comma-separated numerator-minus-denominator contrasts. When blank, infer one only when exactly two groups have at least two selected samples each [default: blank]"),
  make_option("--covariate_columns", type = "character", default = ""),
  make_option("--batch_effect_columns", type = "character", default = "auto", help = "Comma-separated technical batch columns; auto uses Batch for raw_counts only when that metadata column exists, and otherwise uses no batch term"),
  make_option("--donor_variable_column", type = "character", default = ""),
  make_option("--filter_low_expression", type = "character", default = "auto"),
  make_option("--return_batch_corrected_values", type = "character", default = "auto"),
  make_option("--remove_donor_effect_for_downstream", type = "character", default = "auto"),
  make_option("--normalization_method", type = "character", default = "auto"),
  make_option("--write_normalization_diagnostics", type = "character", default = "auto"),
  make_option("--summarization_method", type = "character", default = "auto"),
  make_option("--normalization_factors", type = "character", default = "", help = "Optional table of released library sizes and TMM factors (sample column or sample_name, library_size, norm_factor or tmm_factor). When given, factors are not recomputed on the selected samples and low-expression filtering must stay off [default: blank]"),
  make_option("--normalization_scope", type = "character", default = "selected_samples", help = "selected_samples: filter and normalize only the compared samples; supplied_matrix: filter low-count genes and compute normalization factors on every sample column of --counts, then select the compared samples [default: %default]"),
  make_option("--low_count_filter", type = "character", default = "cpm", help = "supplied_matrix only. cpm: filter unfiltered counts with the CPM rule below; none: counts were already filtered upstream, keep every gene [default: %default]"),
  make_option("--whole_matrix_cpm_threshold", type = "double", default = 0.1, help = "supplied_matrix gene filter: CPM strictly above this value [default: %default]"),
  make_option("--whole_matrix_min_samples", type = "integer", default = 3L, help = "supplied_matrix gene filter: in at least this many samples of the whole matrix [default: %default]"),
  make_option("--paired_design", type = "character", default = "duplicate_correlation", help = "How --donor_variable_column is modelled: duplicate_correlation or blocked (donor as a fixed effect) [default: %default]"),
  make_option("--numeric_covariate_columns", type = "character", default = "", help = "Comma-separated covariate columns (also listed in --covariate_columns) to model as numeric, centred and scaled"),
  make_option("--output_dir", type = "character", default = "results")
)
opt <- parse_args(OptionParser(option_list = option_list))

input_type <- tolower(trimws(opt$input_type))
if (!input_type %in% c("table", "moo")) stop("--input_type must be table or moo.")
analysis_mode <- tolower(trimws(opt$analysis_mode))
if (!analysis_mode %in% c("raw_counts", "harmony_mean_expression", "sct_mean_expression")) {
  stop("--analysis_mode must be raw_counts, harmony_mean_expression, or sct_mean_expression.")
}
if (input_type == "moo") {
  if (!identical(analysis_mode, "raw_counts")) {
    stop("MOO input only supports --analysis_mode raw_counts.")
  }
  if (nzchar(opt$pseudobulk_manifest)) {
    stop("--pseudobulk_manifest is only valid for table input.")
  }
  if (!nzchar(opt$moo)) stop("--moo is required for MOO input.")
  if (!file.exists(opt$moo)) stop("MOO file does not exist: ", opt$moo)
  if (!requireNamespace("OmixMOSuite", quietly = TRUE)) {
    stop("MOO input requires the optional OmixMOSuite bridge and its MOSuite dependency.")
  }
  moo_path <- normalizePath(opt$moo, mustWork = TRUE)
  standard_input <- OmixMOSuite::omix_read_mosuite_rds(moo_path, count_type = "raw")
  counts <- standard_input$counts
  metadata <- standard_input$metadata
  opt$gene_names_column <- standard_input$feature_id_column
  opt$sample_names_column <- standard_input$sample_id_column
  input_summary <- c(
    paste("input type: MOO"),
    paste("MOO file:", moo_path),
    paste("MOO count layer:", standard_input$provenance$count_type)
  )
} else {
  counts_path <- required_path(opt$counts, "counts")
  metadata_path <- required_path(opt$metadata, "metadata")
  manifest <- read_pseudobulk_manifest(opt$pseudobulk_manifest, analysis_mode)
  counts <- read_tabular_input(counts_path)
  metadata <- read_tabular_input(metadata_path)
  input_summary <- c(
    paste("input type: table"),
    paste("counts input:", counts_path),
    paste("metadata input:", metadata_path),
    if (is.null(manifest)) "pseudobulk manifest: not supplied" else paste("pseudobulk manifest:", manifest$path)
  )
}

selected_samples <- split_csv(opt$samples_to_include)
if (length(selected_samples) == 0L) {
  if (!opt$sample_names_column %in% names(metadata)) {
    stop("Sample ID column '", opt$sample_names_column, "' was not found in metadata.")
  }
  selected_samples <- intersect(as.character(metadata[[opt$sample_names_column]]), names(counts))
}
if (length(selected_samples) == 0L) stop("No selected metadata sample IDs occur in the count table.")
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

normalization_factors <- NULL
if (nzchar(opt$normalization_factors)) {
  factors_path <- required_path(opt$normalization_factors, "normalization_factors")
  normalization_factors <- read_tabular_input(factors_path)
  input_summary <- c(input_summary, paste("normalization factors:", factors_path))
}

results <- omix_deg_analysis(
  Dataset = counts,
  Metadata_Table = metadata,
  sample_names_column = opt$sample_names_column,
  samples_to_include = selected_samples,
  gene_names_column = opt$gene_names_column,
  contrast_variable_columns = split_csv(opt$contrast_variable_columns),
  contrasts = split_csv(opt$contrasts),
  covariate_columns = split_csv(opt$covariate_columns),
  donor_variable_column = split_csv(opt$donor_variable_column),
  batch_effect_columns = if (identical(tolower(trimws(opt$batch_effect_columns)), "auto")) {
    .omix_deg_auto_batch_effect_columns(
      metadata[metadata[[opt$sample_names_column]] %in% selected_samples, , drop = FALSE],
      analysis_mode
    )
  } else {
    split_csv(opt$batch_effect_columns)
  },
  analysis_mode = analysis_mode,
  filter_low_expression = as_auto_logical(opt$filter_low_expression, "filter_low_expression"),
  normalization_method = opt$normalization_method,
  normalization_diagnostics = if (
    identical(tolower(trimws(opt$write_normalization_diagnostics)), "auto") &&
      identical(analysis_mode, "raw_counts")
  ) TRUE else as_auto_logical(opt$write_normalization_diagnostics, "write_normalization_diagnostics"),
  diagnostics_output_dir = opt$output_dir,
  return_batch_corrected_values = as_auto_logical(opt$return_batch_corrected_values, "return_batch_corrected_values"),
  remove_donor_effect_for_downstream = as_auto_logical(opt$remove_donor_effect_for_downstream, "remove_donor_effect_for_downstream"),
  summarization_method = opt$summarization_method,
  normalization_factors = normalization_factors,
  normalization_scope = tolower(trimws(opt$normalization_scope)),
  low_count_filter = tolower(trimws(opt$low_count_filter)),
  whole_matrix_cpm_threshold = opt$whole_matrix_cpm_threshold,
  whole_matrix_min_samples = opt$whole_matrix_min_samples,
  paired_design = tolower(trimws(opt$paired_design)),
  numeric_covariate_columns = split_csv(opt$numeric_covariate_columns)
)

utils::write.csv(results, file.path(opt$output_dir, "DEG_Analysis.csv"), row.names = FALSE, na = "")
output_samples <- selected_samples[selected_samples %in% names(results)]
if (length(output_samples) == 0L) {
  stop("The DEG result does not contain any modeled sample-expression columns for metadata export.")
}
output_metadata <- metadata[
  match(output_samples, as.character(metadata[[opt$sample_names_column]])),
  ,
  drop = FALSE
]
utils::write.csv(
  output_metadata,
  file.path(opt$output_dir, "Sample_Metadata.csv"),
  row.names = FALSE,
  na = ""
)
run_summary <- attr(results, "omix_deg_run")
writeLines(c(
  "OMIX DEG Analysis run summary",
  input_summary,
  paste("analysis mode:", run_summary$analysis_mode),
  paste("input matrix type:", run_summary$input_matrix_type),
  paste("model type:", run_summary$model_type),
  paste("requested contrasts:", if (length(run_summary$requested_contrasts)) paste(run_summary$requested_contrasts, collapse = ",") else "<blank>"),
  paste("resolved contrasts:", paste(run_summary$resolved_contrasts, collapse = ",")),
  paste("contrast source:", run_summary$contrast_source),
  paste("group label mapping:", paste0(names(run_summary$group_label_mapping), "=", unname(run_summary$group_label_mapping), collapse = ",")),
  paste("group replicate counts:", paste0(names(run_summary$group_replicate_counts), "=", as.integer(run_summary$group_replicate_counts), collapse = ",")),
  paste(
    "variance model:",
    if (identical(run_summary$analysis_mode, "raw_counts")) "voom precision weights plus ebayes" else run_summary$variance_model
  ),
  paste("normalization profile:", run_summary$normalization_method),
  paste("normalization factor source:", run_summary$normalization_factor_source),
  paste("normalization scope:", run_summary$normalization_scope),
  paste(
    "whole-matrix normalization:",
    if (is.null(run_summary$whole_matrix_normalization)) "not used" else with(run_summary$whole_matrix_normalization, paste0(
      samples, " samples; genes ", genes_kept, " of ", genes_before_filtering, " kept (",
      if (identical(low_count_filter, "none")) "no filter: counts declared pre-filtered" else
        paste0("CPM > ", cpm_threshold, " in >= ", min_samples, " samples"), ")"
    ))
  ),
  paste("paired design:", run_summary$paired_design),
  paste("numeric covariates:", if (length(run_summary$numeric_covariates)) paste(run_summary$numeric_covariates, collapse = ", ") else "none"),
  paste("library-size normalization:", run_summary$library_size_normalization),
  paste("voom-scale normalization:", run_summary$voom_scale_normalization),
  paste(
    "voom trend span:",
    if (identical(run_summary$analysis_mode, "raw_counts")) run_summary$voom_trend_span else "not applicable"
  ),
  paste(
    "voom adaptive span:",
    if (identical(run_summary$analysis_mode, "raw_counts")) {
      tolower(as.character(run_summary$voom_adaptive_span))
    } else {
      "not applicable"
    }
  ),
  paste("normalization diagnostics:", if (length(run_summary$normalization_diagnostic_files) == 0L) "not written" else paste(basename(run_summary$normalization_diagnostic_files), collapse = ", ")),
  paste("genes before filtering:", run_summary$genes_before_filtering),
  paste("genes modelled:", run_summary$genes_modelled),
  paste("expression output:", run_summary$expression_output),
  paste("adjusted columns:", paste(run_summary$adjusted_columns, collapse = ", "))
), file.path(opt$output_dir, "run_summary.txt"))
message("Wrote results to ", normalizePath(opt$output_dir, mustWork = TRUE))
