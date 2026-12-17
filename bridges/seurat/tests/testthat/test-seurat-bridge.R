make_seurat_fixture <- function() {
  counts <- Matrix::Matrix(
    c(
      10L, 12L, 15L, 20L, 21L, 25L, 30L, 31L, 35L, 40L, 42L, 45L,
      2L, 3L, 1L, 5L, 5L, 7L, 1L, 1L, 2L, 3L, 2L, 4L,
      0L, 1L, 0L, 2L, 1L, 1L, 0L, 1L, 1L, 2L, 2L, 3L
    ),
    nrow = 3L,
    dimnames = list(
      c("GeneA", "GeneB", "GeneC"),
      paste0("Cell", seq_len(12L))
    ),
    sparse = TRUE
  )
  metadata <- data.frame(
    donor = rep(c("D1", "D2", "D3"), each = 4L),
    condition = rep(rep(c("ctrl", "stim"), each = 2L), 3L),
    cell_type = rep("Mono", 12L),
    Batch = rep(c("Run1", "Run2", "Run3"), each = 4L),
    qc_status = rep("pass", 12L),
    row.names = colnames(counts),
    stringsAsFactors = FALSE
  )
  SeuratObject::CreateSeuratObject(counts = counts, meta.data = metadata, assay = "RNA")
}

test_that("Seurat bridge extracts raw RNA counts without full Seurat", {
  object <- make_seurat_fixture()
  extracted <- omix_seurat_extract(object, assay = "RNA", layer = "counts")

  expect_s3_class(extracted, "omix_seurat_cells")
  expect_s4_class(extracted$counts, "dgCMatrix")
  expect_identical(rownames(extracted$metadata), colnames(extracted$counts))
  expect_equal(extracted$provenance$assay, "RNA")
  expect_false("Seurat" %in% loadedNamespaces())
})

test_that("Seurat bridge enumerates exact post-filter cell-type labels", {
  object <- make_seurat_fixture()
  object$cell_type[c("Cell1", "Cell2", "Cell3", "Cell4")] <- "B cells"
  object$qc_status[c("Cell1", "Cell2")] <- "fail"

  labels <- omix_seurat_list_cell_types(
    object,
    cell_type_column = "cell_type",
    cell_filter_column = "qc_status",
    cell_filter_values = "pass"
  )
  expect_identical(labels$CellType, c("B cells", "Mono"))
  expect_identical(labels$Cells, c(2L, 8L))

  expect_error(
    omix_seurat_list_cell_types(
      object,
      cell_type_column = "cell_type",
      cell_filter_column = "qc_status",
      cell_filter_values = "missing"
    ),
    "No non-missing cell-type labels remain"
  )
})

test_that("Seurat bridge creates aligned donor-by-condition pseudobulk input", {
  object <- make_seurat_fixture()
  input <- omix_seurat_to_input(
    object,
    donor_column = "donor",
    group_column = "condition",
    cell_type_column = "cell_type",
    cell_type = "Mono",
    sample_metadata_columns = "Batch",
    cell_filter_column = "qc_status",
    cell_filter_values = "pass",
    min_cells = 2L
  )

  expect_s3_class(input, "omix_standard_input")
  expect_equal(input$sample_columns, c("D1__ctrl", "D1__stim", "D2__ctrl", "D2__stim", "D3__ctrl", "D3__stim"))
  expect_equal(input$metadata$Cells, rep(2L, 6L))
  expect_equal(input$metadata$Batch, c("Run1", "Run1", "Run2", "Run2", "Run3", "Run3"))
  expect_identical(names(input$counts)[[1L]], "GeneName")
  expect_equal(input$counts$D1__ctrl, c(30, 33, 40))
  expect_equal(input$provenance$aggregation, "sum_by_donor_and_group")
  expect_equal(input$provenance$cell_filter_values, "pass")
})

test_that("Seurat bridge creates direct-limma donor means from a declared expression layer", {
  object <- make_seurat_fixture()
  raw_counts <- SeuratObject::LayerData(object, assay = "RNA", layer = "counts")
  corrected_expression <- log2(as.matrix(raw_counts) + 1)
  object <- SeuratObject::SetAssayData(
    object,
    assay = "RNA",
    layer = "harmony_corrected",
    new.data = corrected_expression
  )

  extracted <- omix_seurat_extract_expression(
    object,
    assay = "RNA",
    layer = "harmony_corrected"
  )
  expect_s3_class(extracted, "omix_seurat_expression_cells")
  expect_equal(extracted$provenance$source_matrix_type, "continuous_gene_expression")

  input <- omix_seurat_to_expression_input(
    object,
    donor_column = "donor",
    group_column = "condition",
    cell_type_column = "cell_type",
    cell_type = "Mono",
    sample_metadata_columns = "Batch",
    assay = "RNA",
    layer = "harmony_corrected",
    min_cells = 2L
  )
  expect_s3_class(input, "omix_expression_input")
  expect_equal(input$sample_columns, c("D1__ctrl", "D1__stim", "D2__ctrl", "D2__stim", "D3__ctrl", "D3__stim"))
  expect_equal(input$metadata$Cells, rep(2L, 6L))
  expect_equal(
    input$expression$D1__ctrl,
    unname(rowMeans(corrected_expression[, c("Cell1", "Cell2"), drop = FALSE]))
  )
  expect_equal(input$provenance$aggregation, "mean_by_donor_and_group")
})

test_that("Seurat bridge reads data from a legacy Assay slot", {
  object <- make_seurat_fixture()
  raw_counts <- SeuratObject::LayerData(object, assay = "RNA", layer = "counts")
  corrected_expression <- log2(as.matrix(raw_counts) + 1)

  # CreateAssayObject deliberately creates the legacy slot-based `Assay`
  # representation rather than an Assay5 layer collection. The Harmony name is
  # representative; the bridge fallback is generic for any declared assay.
  legacy_assay <- SeuratObject::CreateAssayObject(counts = raw_counts)
  methods::slot(legacy_assay, "data") <- Matrix::Matrix(
    corrected_expression,
    sparse = TRUE
  )
  object[["Harmony"]] <- legacy_assay
  expect_s4_class(object[["Harmony"]], "Assay")
  expect_true("data" %in% methods::slotNames(object[["Harmony"]]))

  extracted <- omix_seurat_extract_expression(
    object,
    assay = "Harmony",
    layer = "data"
  )
  expect_s3_class(extracted, "omix_seurat_expression_cells")
  expect_equal(as.matrix(extracted$expression), corrected_expression)
  expect_identical(rownames(extracted$metadata), colnames(corrected_expression))
  expect_equal(extracted$provenance$assay, "Harmony")
  expect_equal(extracted$provenance$layer, "data")
})

test_that("Seurat bridge rejects non-invariant retained sample metadata", {
  object <- make_seurat_fixture()
  object$Batch[c("Cell1", "Cell2")] <- c("Run1", "RunX")

  expect_error(
    omix_seurat_to_input(
      object,
      donor_column = "donor",
      group_column = "condition",
      cell_type_column = "cell_type",
      cell_type = "Mono",
      sample_metadata_columns = "Batch",
      min_cells = 2L
    ),
    "Retained sample metadata must be invariant"
  )
})

test_that("Seurat bridge reports under-populated donor-by-group profiles", {
  object <- make_seurat_fixture()
  expect_error(
    omix_seurat_to_input(
      object,
      donor_column = "donor",
      group_column = "condition",
      cell_type_column = "cell_type",
      cell_type = "Mono",
      min_cells = 3L
    ),
    "fewer than 3 cells"
  )
})

test_that("Seurat bridge reads serialized objects", {
  path <- tempfile(fileext = ".rds")
  saveRDS(make_seurat_fixture(), path)
  input <- omix_read_seurat_rds(
    path,
    donor_column = "donor",
    group_column = "condition",
    cell_type_column = "cell_type",
    cell_type = "Mono",
    min_cells = 2L
  )

  expect_s3_class(input, "omix_standard_input")
  expect_equal(ncol(input$counts), 7L)
})

test_that("pooling includes mixed and unannotated cells within each donor and group", {
  object <- make_seurat_fixture()
  object$cell_type <- rep(c("Mono", "B", NA, "Mono"), 3L)
  object$qc_status[1L] <- "fail"
  convert <- function(...) omix_seurat_to_input(
    object, "donor", "condition", min_cells = 2L, ...
  )
  expect_error(convert(), "cell_type_column")
  expect_error(convert(pooled = TRUE, cell_type = "Mono"), "Omit")
  expect_error(convert(pooled = TRUE, cell_type_column = "cell_type"), "Omit")
  result <- convert(pooled = TRUE)
  expect_identical(result$provenance$cell_category_mode, "pooled")
  expect_true(all(result$metadata$CellType == "pooled"))
  expect_identical(result$metadata$Cells, rep(2L, 6L))
  expect_identical(result$metadata$Sample, names(result$counts)[-1L])
  filtered <- function(values, ...) convert(
    pooled = TRUE, cell_filter_column = "qc_status", cell_filter_values = values, ...
  )
  expect_error(filtered("missing"), "No cells remain")
  expect_error(filtered("pass"), "fewer than 2")
  dropped <- filtered("pass", on_insufficient_cells = "drop")
  expect_identical(dropped$metadata$Sample, result$metadata$Sample[-1L])
  expect_identical(dropped$counts, result$counts[, -2L])
})
