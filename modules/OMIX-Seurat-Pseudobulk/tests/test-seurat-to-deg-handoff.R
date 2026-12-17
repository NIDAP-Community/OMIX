#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this test with Rscript tests/test-seurat-to-deg-handoff.R")
}
module_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."))
repo_root <- normalizePath(file.path(module_root, "..", ".."))
required_packages <- c("OmixSeurat", "SeuratObject", "Matrix", "edgeR", "limma")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  message(
    "SKIP: Seurat-to-DEG handoff integration requires: ",
    paste(missing_packages, collapse = ", ")
  )
} else {
  source(file.path(module_root, "R", "Seurat_Pseudobulk.R"))
  source(file.path(repo_root, "modules", "OMIX-DEG-Analysis", "R", "OMIX_DEG_Analysis.R"))
  source(file.path(repo_root, "modules", "OMIX-Limma-Analysis", "R", "OMIX_Limma_Analysis.R"))

  deg_cli <- file.path(
    repo_root, "modules", "OMIX-DEG-Analysis", "scripts", "run_deg_analysis.R"
  )
  limma_cli <- file.path(
    repo_root, "modules", "OMIX-Limma-Analysis", "scripts", "run_limma_analysis.R"
  )

  assert_bundle_alignment <- function(bundle) {
    matrix <- utils::read.csv(bundle$matrix_path, check.names = FALSE)
    metadata <- utils::read.csv(bundle$metadata_path, check.names = FALSE)
    sample_ids <- as.character(metadata$Sample)
    stopifnot(
      !anyDuplicated(sample_ids),
      identical(names(matrix)[-1L], sample_ids),
      identical(bundle$input$sample_columns, sample_ids)
    )
    sample_ids
  }

  run_cli <- function(script, arguments) {
    output <- suppressWarnings(system2(
      file.path(R.home("bin"), "Rscript"),
      c(script, arguments),
      stdout = TRUE,
      stderr = TRUE
    ))
    status <- attr(output, "status")
    if (!is.null(status)) {
      stop(
        "CLI failed with status ", status, ":\n",
        paste(output, collapse = "\n"),
        call. = FALSE
      )
    }
    invisible(output)
  }

  assert_downstream_alignment <- function(result_path, metadata_path, expected_samples) {
    result <- utils::read.csv(result_path, check.names = FALSE)
    metadata <- utils::read.csv(metadata_path, check.names = FALSE)
    stopifnot(
      identical(as.character(metadata$Sample), expected_samples),
      identical(tail(names(result), length(expected_samples)), expected_samples)
    )
  }

  set.seed(17)
  metadata <- data.frame(
    donor = rep(c("D1", "D2", "D3"), each = 4L),
    condition = rep(rep(c("A", "B"), each = 2L), 3L),
    cell_category = "Mono",
    Batch = rep(c("Run1", "Run2", "Run3"), each = 4L),
    row.names = paste0("Cell", seq_len(12L)),
    stringsAsFactors = FALSE
  )
  counts <- matrix(
    stats::rpois(200L * nrow(metadata), lambda = 12),
    nrow = 200L,
    dimnames = list(paste0("Gene", seq_len(200L)), rownames(metadata))
  )
  counts[seq_len(30L), metadata$condition == "B"] <-
    counts[seq_len(30L), metadata$condition == "B"] + 15L
  object <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(counts, sparse = TRUE),
    meta.data = metadata,
    assay = "RNA"
  )
  rds_path <- tempfile(fileext = ".rds")
  output_dir <- tempfile("omix-seurat-to-deg-")
  saveRDS(object, rds_path)

  pseudobulk <- omix_seurat_pseudobulk(
    seurat_rds = rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category = "Mono",
    metadata_columns = "Batch",
    min_cells = 2L,
    output_dir = output_dir
  )
  raw_sample_ids <- assert_bundle_alignment(pseudobulk)
  # A collection retains the same donor-level pseudobulk semantics for each
  # exact cell category. It does not pool cells across labels.
  object$cell_category[seq(1L, ncol(object), by = 2L)] <- "B cells"
  object$cell_category[seq(2L, ncol(object), by = 2L)] <- "Mono"
  saveRDS(object, rds_path)
  selection_path <- tempfile(fileext = ".csv")
  utils::write.csv(
    data.frame(CellCategory = c("Mono", "B cells"), check.names = FALSE),
    selection_path,
    row.names = FALSE
  )
  collection <- omix_seurat_pseudobulk_collection(
    seurat_rds = rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category_mode = "selected",
    cell_category_selection = selection_path,
    min_cells = 1L,
    output_dir = tempfile("omix-seurat-collection-")
  )
  collection_catalog <- utils::read.csv(collection$catalog_path, check.names = FALSE)
  stopifnot(
    identical(collection$selected_cell_categories, c("Mono", "B cells")),
    all(c("CellCategoryID", "ProfileEligibility", "MatrixPath", "SourceSeuratRds") %in% names(collection_catalog)),
    all(collection_catalog$ProfileEligibility == "eligible"),
    length(unique(collection_catalog$CellCategoryID)) == 2L,
    all(file.exists(file.path(dirname(collection$catalog_path), collection_catalog$MatrixPath)))
  )
  all_collection <- omix_seurat_pseudobulk_collection(
    seurat_rds = rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category_mode = "all",
    min_cells = 1L,
    output_dir = tempfile("omix-seurat-all-collection-")
  )
  stopifnot(identical(all_collection$selected_cell_categories, c("B cells", "Mono")))
  unknown_selection_path <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(CellCategory = "Absent"), unknown_selection_path, row.names = FALSE)
  unknown_selection <- tryCatch(
    omix_seurat_pseudobulk_collection(
      seurat_rds = rds_path,
      donor_column = "donor",
      group_column = "condition",
      cell_category_column = "cell_category",
      cell_category_mode = "selected",
      cell_category_selection = unknown_selection_path,
      min_cells = 1L,
      output_dir = tempfile("omix-seurat-unknown-collection-")
    ),
    error = identity
  )
  stopifnot(inherits(unknown_selection, "error"))
  stopifnot(grepl("absent after the cell filter", conditionMessage(unknown_selection), fixed = TRUE))
  insufficient_collection <- tryCatch(
    omix_seurat_pseudobulk_collection(
      seurat_rds = rds_path,
      donor_column = "donor",
      group_column = "condition",
      cell_category_column = "cell_category",
      cell_category_mode = "all",
      min_cells = 2L,
      on_insufficient_cells = "error",
      output_dir = tempfile("omix-seurat-insufficient-collection-")
    ),
    error = identity
  )
  stopifnot(inherits(insufficient_collection, "error"))
  stopifnot(grepl("fewer than 2 cells", conditionMessage(insufficient_collection), fixed = TRUE))
  all_invalid_collection <- tryCatch(
    omix_seurat_pseudobulk_collection(
      seurat_rds = rds_path,
      donor_column = "donor",
      group_column = "condition",
      cell_category_column = "cell_category",
      cell_category_mode = "all",
      min_cells = 2L,
      on_insufficient_cells = "drop",
      output_dir = tempfile("omix-seurat-dropped-collection-")
    ),
    error = identity
  )
  stopifnot(inherits(all_invalid_collection, "error"))
  stopifnot(grepl("fewer than two groups remain", conditionMessage(all_invalid_collection), fixed = TRUE))
  # With drop, a collection containing both testable and under-populated
  # categories writes the testable bundle and records the omitted category rather
  # than failing the entire collection.
  mixed_metadata <- data.frame(
    donor = rep(c("D1", "D2", "D3"), each = 7L),
    condition = rep(c(rep("A", 4L), rep("B", 3L)), 3L),
    cell_category = rep(c("B cells", "B cells", "Mono", "Mono", "B cells", "Mono", "Mono"), 3L),
    Batch = rep(c("Run1", "Run2", "Run3"), each = 7L),
    row.names = paste0("MixedCell", seq_len(21L)),
    stringsAsFactors = FALSE
  )
  set.seed(20261112)
  mixed_counts <- matrix(
    stats::rpois(200L * nrow(mixed_metadata), lambda = 12),
    nrow = 200L,
    dimnames = list(paste0("MixedGene", seq_len(200L)), rownames(mixed_metadata))
  )
  mixed_object <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(mixed_counts, sparse = TRUE),
    meta.data = mixed_metadata,
    assay = "RNA"
  )
  mixed_rds_path <- tempfile(fileext = ".rds")
  saveRDS(mixed_object, mixed_rds_path)
  dropped_collection <- omix_seurat_pseudobulk_collection(
    seurat_rds = mixed_rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category_mode = "all",
    min_cells = 2L,
    on_insufficient_cells = "drop",
    output_dir = tempfile("omix-seurat-dropped-collection-")
  )
  dropped_catalog <- utils::read.csv(dropped_collection$catalog_path, check.names = FALSE)
  dropped_manifest <- base::read.dcf(dropped_collection$collection_manifest_path)
  stopifnot(
    identical(dropped_collection$selected_cell_categories, c("B cells", "Mono")),
    identical(dropped_collection$written_cell_categories, "Mono"),
    identical(dropped_collection$dropped_cell_categories, "B cells"),
    length(dropped_collection$bundles) == 1L,
    all(dropped_catalog$CellCategoryEligibility[dropped_catalog$CellCategory == "Mono"] == "included"),
    all(dropped_catalog$CellCategoryEligibility[dropped_catalog$CellCategory == "B cells"] == "dropped_fewer_than_two_groups"),
    all(is.na(dropped_catalog$MatrixPath[dropped_catalog$CellCategory == "B cells"])),
    all(file.exists(file.path(
      dirname(dropped_collection$catalog_path),
      dropped_catalog$MatrixPath[dropped_catalog$CellCategory == "Mono"]
    ))),
    identical(unname(dropped_manifest[1L, "selected_cell_category_count"]), "2"),
    identical(unname(dropped_manifest[1L, "written_cell_category_count"]), "1"),
    identical(unname(dropped_manifest[1L, "dropped_cell_category_count"]), "1")
  )
  # Restore the original one-cell-category fixture before the established raw,
  # Harmony, and SCT handoff checks below.
  object$cell_category <- "Mono"
  saveRDS(object, rds_path)
  deg <- omix_deg_analysis(
    Dataset = pseudobulk$input$counts,
    Metadata_Table = pseudobulk$input$metadata,
    sample_names_column = "Sample",
    samples_to_include = pseudobulk$input$sample_columns,
    gene_names_column = "GeneName",
    contrast_variable_columns = "Group",
    contrasts = "B-A",
    batch_effect_columns = "Batch"
  )
  stopifnot(all(c("GeneName", "B-A_logFC", "B-A_pval", "B-A_adjpval") %in% names(deg)))
  stopifnot(identical(tail(names(deg), 6L), pseudobulk$input$sample_columns))

  raw_deg_output <- tempfile("omix-raw-pseudobulk-deg-")
  run_cli(deg_cli, c(
    "--input_type", "table",
    "--analysis_mode", "raw_counts",
    "--counts", pseudobulk$matrix_path,
    "--metadata", pseudobulk$metadata_path,
    "--pseudobulk_manifest", pseudobulk$manifest_path,
    "--contrasts", "B-A",
    "--batch_effect_columns", "Batch",
    "--write_normalization_diagnostics", "false",
    "--output_dir", raw_deg_output
  ))
  assert_downstream_alignment(
    file.path(raw_deg_output, "DEG_Analysis.csv"),
    file.path(raw_deg_output, "Sample_Metadata.csv"),
    raw_sample_ids
  )

  corrected_expression <- log2(as.matrix(counts) + 1)
  object[["Harmony"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(counts, sparse = TRUE)
  )
  object <- SeuratObject::SetAssayData(
    object,
    assay = "Harmony",
    layer = "data",
    new.data = corrected_expression
  )
  saveRDS(object, rds_path)
  harmony_means <- omix_seurat_pseudobulk(
    seurat_rds = rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category = "Mono",
    metadata_columns = "Batch",
    aggregation_method = "mean_harmony_corrected_expression",
    min_cells = 2L,
    output_dir = tempfile("omix-seurat-harmony-means-")
  )
  harmony_sample_ids <- assert_bundle_alignment(harmony_means)
  harmony_manifest <- base::read.dcf(harmony_means$manifest_path)
  stopifnot(identical(unname(harmony_manifest[1L, "expected_downstream_module"]), "OMIX-Limma-Analysis"))
  stopifnot(identical(unname(harmony_manifest[1L, "recommended_variance_model"]), "ebayes"))
  harmony_limma <- omix_limma_analysis(
    Dataset = harmony_means$input$expression,
    Metadata_Table = harmony_means$input$metadata,
    sample_names_column = "Sample",
    samples_to_include = harmony_means$input$sample_columns,
    gene_names_column = "GeneName",
    contrast_variable_columns = "Group",
    contrasts = "B-A",
    donor_variable_column = "Donor",
    input_kind = "log2_expression",
    variance_model = "ebayes"
  )
  stopifnot(all(c("Gene", "B-A_logFC", "B-A_pval", "B-A_adjpval") %in% names(harmony_limma)))
  stopifnot(identical(attr(harmony_limma, "omix_limma_run")$variance_model, "ebayes"))

  harmony_deg <- omix_deg_analysis(
    Dataset = harmony_means$input$expression,
    Metadata_Table = harmony_means$input$metadata,
    sample_names_column = "Sample",
    samples_to_include = harmony_means$input$sample_columns,
    gene_names_column = "GeneName",
    contrast_variable_columns = "Group",
    contrasts = "B-A",
    donor_variable_column = "Donor",
    analysis_mode = "harmony_mean_expression"
  )
  stopifnot(
    identical(attr(harmony_deg, "omix_deg_run")$analysis_mode, "harmony_mean_expression"),
    identical(tail(names(harmony_deg), length(harmony_sample_ids)), harmony_sample_ids)
  )

  harmony_limma_output <- tempfile("omix-harmony-limma-")
  run_cli(limma_cli, c(
    "--matrix", harmony_means$matrix_path,
    "--metadata", harmony_means$metadata_path,
    "--pseudobulk_manifest", harmony_means$manifest_path,
    "--contrasts", "B-A",
    "--donor_variable_column", "Donor",
    "--output_dir", harmony_limma_output
  ))
  assert_downstream_alignment(
    file.path(harmony_limma_output, "Limma_Analysis.csv"),
    file.path(harmony_limma_output, "Sample_Metadata.csv"),
    harmony_sample_ids
  )
  harmony_summary <- readLines(file.path(harmony_limma_output, "run_summary.txt"))
  stopifnot("variance model: ebayes" %in% harmony_summary)

  sct_data <- log1p(as.matrix(counts))
  object[["SCT"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(counts, sparse = TRUE)
  )
  object <- SeuratObject::SetAssayData(
    object,
    assay = "SCT",
    layer = "data",
    new.data = sct_data
  )
  saveRDS(object, rds_path)
  sct_means <- omix_seurat_pseudobulk(
    seurat_rds = rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category = "Mono",
    metadata_columns = "Batch",
    aggregation_method = "mean_sctransform_expression",
    min_cells = 2L,
    output_dir = tempfile("omix-seurat-sct-means-")
  )
  sct_sample_ids <- assert_bundle_alignment(sct_means)
  sct_expected <- rowMeans(sct_data[, metadata$donor == "D1" & metadata$condition == "A", drop = FALSE]) / log(2)
  stopifnot(isTRUE(all.equal(
    sct_means$input$expression$D1__A,
    unname(sct_expected)
  )))
  sct_manifest <- base::read.dcf(sct_means$manifest_path)
  stopifnot(identical(unname(sct_manifest[1L, "matrix_type"]), "sctransform_mean_log2_expression"))
  stopifnot(identical(unname(sct_manifest[1L, "expected_downstream_module"]), "OMIX-Limma-Analysis"))
  stopifnot(identical(unname(sct_manifest[1L, "recommended_variance_model"]), "ebayes_trend"))
  sct_limma <- omix_limma_analysis(
    Dataset = sct_means$input$expression,
    Metadata_Table = sct_means$input$metadata,
    sample_names_column = "Sample",
    samples_to_include = sct_means$input$sample_columns,
    gene_names_column = "GeneName",
    contrast_variable_columns = "Group",
    contrasts = "B-A",
    donor_variable_column = "Donor",
    input_kind = "log2_expression",
    variance_model = "ebayes_trend"
  )
  stopifnot(all(c("Gene", "B-A_logFC", "B-A_pval", "B-A_adjpval") %in% names(sct_limma)))
  stopifnot(identical(attr(sct_limma, "omix_limma_run")$variance_model, "ebayes_trend"))

  sct_deg <- omix_deg_analysis(
    Dataset = sct_means$input$expression,
    Metadata_Table = sct_means$input$metadata,
    sample_names_column = "Sample",
    samples_to_include = sct_means$input$sample_columns,
    gene_names_column = "GeneName",
    contrast_variable_columns = "Group",
    contrasts = "B-A",
    donor_variable_column = "Donor",
    analysis_mode = "sct_mean_expression"
  )
  stopifnot(
    identical(attr(sct_deg, "omix_deg_run")$analysis_mode, "sct_mean_expression"),
    identical(tail(names(sct_deg), length(sct_sample_ids)), sct_sample_ids)
  )

  sct_limma_output <- tempfile("omix-sct-limma-")
  run_cli(limma_cli, c(
    "--matrix", sct_means$matrix_path,
    "--metadata", sct_means$metadata_path,
    "--pseudobulk_manifest", sct_means$manifest_path,
    "--contrasts", "B-A",
    "--donor_variable_column", "Donor",
    "--output_dir", sct_limma_output
  ))
  assert_downstream_alignment(
    file.path(sct_limma_output, "Limma_Analysis.csv"),
    file.path(sct_limma_output, "Sample_Metadata.csv"),
    sct_sample_ids
  )
  sct_summary <- readLines(file.path(sct_limma_output, "run_summary.txt"))
  stopifnot("variance model: ebayes_trend" %in% sct_summary)
  # Verify that the collection writer preserves both direct-Limma matrix
  # semantics, not just raw-count collection layout.
  object$cell_category[seq(1L, ncol(object), by = 2L)] <- "B cells"
  object$cell_category[seq(2L, ncol(object), by = 2L)] <- "Mono"
  saveRDS(object, rds_path)
  harmony_collection <- omix_seurat_pseudobulk_collection(
    seurat_rds = rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category_mode = "all",
    aggregation_method = "mean_harmony_corrected_expression",
    min_cells = 1L,
    output_dir = tempfile("omix-seurat-harmony-collection-")
  )
  harmony_collection_manifest <- base::read.dcf(
    harmony_collection$bundles[[1L]]$manifest_path
  )
  stopifnot(identical(
    unname(harmony_collection_manifest[1L, "matrix_type"]),
    "harmony_corrected_mean_expression"
  ))
  sct_collection <- omix_seurat_pseudobulk_collection(
    seurat_rds = rds_path,
    donor_column = "donor",
    group_column = "condition",
    cell_category_column = "cell_category",
    cell_category_mode = "all",
    aggregation_method = "mean_sctransform_expression",
    min_cells = 1L,
    output_dir = tempfile("omix-seurat-sct-collection-")
  )
  sct_collection_manifest <- base::read.dcf(sct_collection$bundles[[1L]]$manifest_path)
  stopifnot(identical(
    unname(sct_collection_manifest[1L, "matrix_type"]),
    "sctransform_mean_log2_expression"
  ))
  # The mixed labels above partition the same cells as the single-label
  # baseline. Pooling must recover those profiles and preserve model routing.
  for (method in c("sum_counts", "mean_harmony_corrected_expression", "mean_sctransform_expression")) {
    pooled <- omix_seurat_pseudobulk(
      seurat_rds = rds_path, donor_column = "donor", group_column = "condition",
      cell_category_mode = "pooled", metadata_columns = "Batch",
      aggregation_method = method, min_cells = 2L, output_dir = tempfile("pooled-")
    )
    baseline <- switch(method, sum_counts = pseudobulk,
                       mean_harmony_corrected_expression = harmony_means,
                       mean_sctransform_expression = sct_means)
    stopifnot(
      identical(assert_bundle_alignment(pooled), raw_sample_ids),
      identical(readLines(pooled$matrix_path), readLines(baseline$matrix_path)),
      all(pooled$input$metadata$CellCategory == "pooled")
    )
    raw <- identical(method, "sum_counts")
    downstream <- tempfile("pooled-analysis-")
    run_cli(if (raw) deg_cli else limma_cli, c(
      if (raw) c("--input_type", "table", "--analysis_mode", "raw_counts",
                 "--batch_effect_columns", "Batch", "--write_normalization_diagnostics", "false",
                 "--counts") else c("--donor_variable_column", "Donor", "--matrix"),
      pooled$matrix_path, "--metadata", pooled$metadata_path,
      "--pseudobulk_manifest", pooled$manifest_path,
      "--contrasts", "B-A", "--output_dir", downstream
    ))
    assert_downstream_alignment(
      file.path(downstream, if (raw) "DEG_Analysis.csv" else "Limma_Analysis.csv"),
      file.path(downstream, "Sample_Metadata.csv"), raw_sample_ids
    )
  }
  message("OMIX Seurat pseudobulk handoff checks passed")
}
