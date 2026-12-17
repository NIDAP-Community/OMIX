#!/usr/bin/env Rscript
# Run in the conversion candidate with the source-built bridge. This fixture
# deliberately has no category column. Each donor has both experimental groups.
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(file), ".."))
cli <- file.path(root, "scripts", "run_seurat_pseudobulk.R")
work <- tempfile("pooled-")
dir.create(work)
run <- function(args, error = NULL) {
  output <- suppressWarnings(system2(
    file.path(R.home("bin"), "Rscript"), shQuote(c(cli, args)),
    stdout = TRUE, stderr = TRUE
  ))
  failed <- !is.null(attr(output, "status"))
  if (failed != !is.null(error) || (failed && !any(grepl(error, output, fixed = TRUE)))) {
    stop("Unexpected CLI result: ", paste(output, collapse = "\n"))
  }
}

rds <- file.path(work, "fixture.rds")
fixture <- file.path(root, "tests", "fixtures", "generate_synthetic_seurat_fixture.R")
stopifnot(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(fixture, rds))) == 0L)
suppressPackageStartupMessages(library(Seurat))
object <- readRDS(rds)
object$CellCategory <- NULL
object$Include <- rep(c("yes", "no", "yes"), ncol(object) / 3L)
saveRDS(object, rds)

args <- c("--seurat_rds", rds, "--donor_column", "Donor", "--group_column", "Group",
          "--metadata_columns", "Batch", "--min_cells", "2")
invalid <- c(args, "--output_dir", file.path(work, "invalid"))
run(invalid, "--cell_category_column is required")
run(c(invalid, "--cell_category_column", "Label"), "--cell_category is required")
for (mode in c("all", "selected")) {
  run(c(invalid, "--cell_category_mode", mode), "--cell_category_column is required")
}
for (field in c("cell_category_column", "cell_category", "cell_category_selection")) {
  run(c(invalid, "--cell_category_mode", "pooled", paste0("--", field), "stale"),
      paste0("--", field))
}
stopifnot(!dir.exists(file.path(work, "invalid")))

methods <- c("sum_counts", "mean_harmony_corrected_expression", "mean_sctransform_expression")
matrices <- c("Pseudobulk_Counts.csv", "Harmony_Mean_Expression.csv", "SCT_Mean_Log2_Expression.csv")
assays <- c("RNA", "Harmony", "SCT")
layers <- c("counts", "data", "data")
models <- c("voom_precision_weights", "ebayes", "ebayes_trend")
for (i in seq_along(methods)) {
  out <- file.path(work, methods[i])
  run(c(args, "--cell_category_mode", "pooled", "--aggregation_method", methods[i],
        "--cell_filter_column", "Include", "--cell_filter_values", "yes", "--output_dir", out))
  profiles <- read.csv(file.path(out, "Pseudobulk_Sample_Metadata.csv"))
  manifest <- read.dcf(file.path(out, "Pseudobulk_Manifest.dcf"))
  matrix <- read.csv(file.path(out, matrices[i]), check.names = FALSE)
  stopifnot(
    nrow(profiles) == 8L, all(profiles$Cells == 2L), all(profiles$CellCategory == "pooled"),
    identical(names(matrix)[-1L], profiles$Sample), all(table(profiles$Donor, profiles$Group) == 1L),
    manifest[1, "cell_category_mode"] == "pooled", manifest[1, "cell_category"] == "pooled",
    manifest[1, "recommended_variance_model"] == models[i],
    manifest[1, "source_assay"] == assays[i], manifest[1, "source_layer"] == layers[i],
    !file.exists(file.path(out, "Cell_Category_Profile_Catalog.csv"))
  )
  # Compute the expected profile directly from the cells, independently of the bridge.
  values <- as.matrix(SeuratObject::LayerData(object[[assays[i]]], layer = layers[i]))
  stopifnot(identical(matrix$GeneName, rownames(values)))
  for (j in seq_len(nrow(profiles))) {
    keep <- object$Donor == profiles$Donor[j] & object$Group == profiles$Group[j] &
      object$Include == "yes"
    stopifnot(sum(keep) == 2L, all(object$Batch[keep] == profiles$Batch[j]))
    selected <- values[, keep, drop = FALSE]
    expected <- switch(i, rowSums(selected), rowMeans(selected), rowMeans(selected) / log(2))
    stopifnot(isTRUE(all.equal(matrix[[j + 1L]], unname(expected), tolerance = 1e-12)))
  }
}
message("Pooled CLI checks passed for RNA, Harmony and SCT")
