script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
module <- normalizePath(file.path(dirname(script), ".."))
source(file.path(module, "R", "OMIX_Gene_Boxplots.R"))
grDevices::pdf(tempfile(fileext = ".pdf"))
root <- Sys.getenv("OMIX_PLOT_QA_DIR", unset = tempfile("figure-editing-"))
dir.create(root, recursive = TRUE)
root <- normalizePath(root)
expression <- read.delim(file.path(module, "tests", "fixtures", "paired-expression.tsv"), check.names = FALSE)
metadata <- read.delim(file.path(module, "tests", "fixtures", "paired-metadata.tsv"), colClasses = "character")
expect_error <- function(code, text) {
  error <- tryCatch({force(code); NULL}, error = conditionMessage)
  stopifnot(!is.null(error), grepl(text, error))
}
args <- list(expression_table = expression, sample_metadata = metadata,
  genes = c("GeneA", "GeneB"), categories = c("Tumor", "Normal"),
  statistics_mode = "within_plot", donor_matching = "required", statistical_method = "paired-t-test",
  category_labels = c(Tumor = "Primary lesion", Normal = "Adjacent tissue"),
  image_width = 3, image_height = 3, image_dpi = 50, save_figure_bundle = TRUE)
initial <- do.call(omix_gene_boxplots, c(args, list(output_dir = file.path(root, "initial"),
  figure_settings = list(schema_version = 1, global = list(x_axis_text_size = 14),
    genes = list(GeneB = list(title = "Custom title"))))))
bundle <- initial$output_files$figure_bundle
stopifnot(file.exists(file.path(bundle, "context.json")),
  identical(initial$figure_settings$GeneA$x_axis_text_size, 14),
  identical(initial$figure_settings$GeneB$title, "Custom title"))
stopifnot(identical(initial$plots$GeneA$scales$get_scales("colour")$name, ""),
  identical(unname(initial$plots$GeneA$scales$get_scales("colour")$labels),
            c("Primary lesion", "Adjacent tissue")))
saved <- jsonlite::unserializeJSON(paste(readLines(file.path(bundle, "context.json")), collapse = "\n"))
stopifnot(identical(saved$analysis_statistics, initial$statistics),
  saved$analysis_summary$statistical_method == "paired-t-test")
# Rendering must never select donors or fit independent statistical models.
compute_stats <- function(...) stop("Unexpected statistical refit")
boxplot_select_donor_pairs <- function(...) stop("Unexpected donor reselection")
updated <- omix_render_gene_boxplots(bundle, file.path(root, "updated"),
  list(schema_version = 1, global = list(font_family = "serif", group_colors = list(Tumor = "#0072B2")),
    genes = list(GeneA = list(legend_position = "none", x_axis_text_size = 18))))
stopifnot(updated$plots$GeneA$theme$axis.text.x$size == 18,
  updated$plots$GeneB$theme$axis.text.x$size == 14,
  updated$plots$GeneA$theme$text$family == "serif",
  updated$plots$GeneA$theme$legend.position == "none",
  updated$plots$GeneB$labels$title == "Custom title",
  updated$settings$GeneA$group_colors$Tumor == "#0072B2",
  identical(unname(tools::md5sum(file.path(bundle, "context.json"))),
            unname(tools::md5sum(file.path(updated$bundle, "context.json")))))
# Repeated edits retain prior customizations and deterministic point positions.
next_version <- omix_render_gene_boxplots(updated$bundle, file.path(root, "next"),
  list(schema_version = 1, genes = list(GeneB = list(title_size = 10))))
stopifnot(next_version$settings$GeneA$legend_position == "none",
  next_version$settings$GeneA$group_colors$Tumor == "#0072B2",
  next_version$settings$GeneB$title == "Custom title",
  next_version$manifest$parent_bundle_id == updated$manifest$bundle_id)
point_data <- function(plot) {
  i <- which(vapply(plot$layers, function(x) inherits(x$geom, "GeomPoint"), logical(1)))
  ggplot2::ggplot_build(plot)$data[[i]][, c("x", "y")]
}
stopifnot(identical(point_data(updated$plots$GeneA), point_data(next_version$plots$GeneA)))
annotation_labels <- function(plot) {
  indices <- which(vapply(plot$layers, function(x) inherits(x$geom, "GeomText"), logical(1)))
  unlist(lapply(ggplot2::ggplot_build(plot)$data[indices], function(x) as.character(x$label)))
}
stopifnot(length(annotation_labels(initial$plots$GeneA)) > 0L,
          identical(annotation_labels(initial$plots$GeneA), annotation_labels(updated$plots$GeneA)))
hidden <- omix_render_gene_boxplots(bundle, file.path(root, "hidden"),
  list(schema_version = 1, global = list(add_annotations = FALSE)))
stopifnot(!length(annotation_labels(hidden$plots$GeneA)))
connected <- omix_render_gene_boxplots(bundle, file.path(root, "connected"),
  list(schema_version = 1, global = list(connect_pairs = TRUE, jitter_height = 10)))
line_index <- which(vapply(connected$plots$GeneA$layers,
  function(x) inherits(x$geom, "GeomLine"), logical(1)))
line_data <- ggplot2::ggplot_build(connected$plots$GeneA)$data[[line_index]]
points <- point_data(connected$plots$GeneA)
stopifnot(identical(sort(line_data$x), sort(points$x)), identical(sort(line_data$y), sort(points$y)))
for (format in c("pdf", "svg", "tiff")) {
  exported <- omix_render_gene_boxplots(updated$bundle, file.path(root, format),
    list(schema_version = 1, global = list(image_format = format)))
  stopifnot(all(file.info(file.path(root, format, exported$manifest$figures))$size > 0))
}
expect_error(omix_render_gene_boxplots(bundle, file.path(root, "invalid"),
  list(schema_version = 1, global = list(statistical_method = "anova"))), "Unsupported figure setting")
expect_error(omix_render_gene_boxplots(bundle, file.path(root, "invalid"),
  list(schema_version = 1, genes = list(Unknown = list(title = "bad")))), "Unknown figure gene")
expect_error(omix_read_figure_settings(list(schema_version = 1, global = list(x_axis_text_size = -1))), "Out-of-range")
expect_error(omix_read_figure_settings(list(schema_version = 1, global = list(point_alpha = 2))), "Out-of-range")
expect_error(omix_render_gene_boxplots(bundle, file.path(root, "updated")), "empty output")
# Restore initial-analysis functions before exercising the other analysis modes.
source(file.path(module, "R", "OMIX_Gene_Boxplots.R"))
args$statistical_method <- "paired-wilcoxon"
wilcoxon <- do.call(omix_gene_boxplots, c(args, list(output_dir = file.path(root, "wilcoxon"))))
args$statistics_mode <- "none"
descriptive <- do.call(omix_gene_boxplots, c(args, list(output_dir = file.path(root, "descriptive"))))
stopifnot(!length(annotation_labels(descriptive$plots$GeneA)))
descriptive_context <- jsonlite::unserializeJSON(paste(readLines(file.path(
  descriptive$output_files$figure_bundle, "context.json")), collapse = "\n"))
stopifnot(descriptive_context$analysis_summary$statistical_method == "none")
args$statistics_mode <- "within_plot"
args$donor_matching <- "none"; args$statistical_method <- "t-test"
unpaired <- do.call(omix_gene_boxplots, c(args, list(output_dir = file.path(root, "unpaired"))))
deg <- data.frame(GeneName = expression$GeneName, check.names = FALSE)
deg[["Tumor-Normal_pval"]] <- c(0.004, 0.01)
deg[["Tumor-Normal_adjpval"]] <- c(0.008, 0.02)
args$statistics_mode <- "precomputed_deg"; args$deg_results <- deg
precomputed <- do.call(omix_gene_boxplots, c(args, list(output_dir = file.path(root, "precomputed"),
  figure_settings = list(schema_version = 1, global = list(x_axis_text_size = 17)))))
for (result in list(unpaired, precomputed)) {
  rendered <- omix_render_gene_boxplots(result$output_files$figure_bundle, tempfile(tmpdir = root),
    list(schema_version = 1, global = list(y_axis_title_size = 16)))
  stopifnot(rendered$plots$GeneA$theme$axis.title.y$size == 16)
}
stopifnot(precomputed$plots$GeneA$theme$axis.text.x$size == 17)
precomputed_context <- jsonlite::unserializeJSON(paste(readLines(file.path(
  precomputed$output_files$figure_bundle, "context.json")), collapse = "\n"))
stopifnot(precomputed_context$analysis_summary$statistical_method == "precomputed_deg",
  precomputed_context$analysis_summary$p_adjust_method == "upstream")
# A render-only request never invokes the public analysis wrapper, either.
omix_gene_boxplots <- function(...) stop("Unexpected analysis invocation")
for (result in list(initial, wilcoxon, descriptive, unpaired, precomputed)) {
  rendered <- omix_render_gene_boxplots(result$output_files$figure_bundle, tempfile(tmpdir = root))
  source_context <- jsonlite::unserializeJSON(paste(readLines(
    file.path(rendered$bundle, "context.json")), collapse = "\n"))
  stopifnot(identical(source_context$analysis_statistics, result$statistics))
}
# CLI discovery and settings files use the same contract as direct R calls.
run_cli <- function(script_name, args) {
  log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(file.path(module, "scripts", script_name)), shQuote(args)),
    stdout = TRUE, stderr = TRUE))
  status <- attr(log, "status")
  if (!is.null(status) && status != 0L) stop(paste(log, collapse = "\n"))
  log
}
schema <- jsonlite::fromJSON(paste(run_cli("render_gene_boxplots.R", "--describe_settings"), collapse = "\n"),
                             simplifyVector = FALSE)
stopifnot(identical(schema, jsonlite::read_json(file.path(module, "schemas", "figure-settings.schema.json"))))
cli_dir <- file.path(root, "cli-initial")
invisible(run_cli("run_gene_boxplots.R", c(
  "--expression_table", file.path(module, "tests", "fixtures", "paired-expression.tsv"),
  "--metadata_table", file.path(module, "tests", "fixtures", "paired-metadata.tsv"),
  "--genes", "GeneA,GeneB", "--categories", "Tumor,Normal", "--statistics_mode", "within_plot",
  "--donor_matching", "required", "--statistical_method", "paired-t-test",
  "--save_figure_bundle", "true", "--image_dpi", "50", "--output_dir", cli_dir)))
patch_path <- file.path(root, "update.json")
jsonlite::write_json(list(schema_version = 1, global = list(x_axis_text_size = 16)),
                     patch_path, auto_unbox = TRUE)
invisible(run_cli("render_gene_boxplots.R", c("--bundle_dir", file.path(cli_dir, "figure_bundle"),
  "--settings", patch_path, "--output_dir", file.path(root, "cli-updated"))))
cli_settings <- jsonlite::read_json(file.path(root, "cli-updated", "figure_bundle", "settings.json"))
stopifnot(cli_settings$genes$GeneA$x_axis_text_size == 16)
manifest_path <- file.path(bundle, "manifest.json")
cat("corrupted", file = file.path(bundle, "context.json"), append = TRUE)
expect_error(omix_render_gene_boxplots(bundle, file.path(root, "corrupt")), "checksum mismatch")
grDevices::dev.off()
cat("Figure edits preserve results, merge scopes, stable points and publication exports\n")
