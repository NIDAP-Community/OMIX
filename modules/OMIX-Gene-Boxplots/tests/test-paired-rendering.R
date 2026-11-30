script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
module_dir <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."))
source(file.path(module_dir, "R", "OMIX_Gene_Boxplots.R"))
grDevices::pdf(tempfile(fileext = ".pdf"))

samples <- c(paste0("T", 1:5), paste0("N", 1:5))
metadata <- data.frame(
  Sample = samples, Group = rep(c("Tumor", "Normal"), each = 5),
  donor_id = rep(paste0("D", 1:5), 2), project_id = "3",
  sample_type_code = rep(c("01", "11"), each = 5), stringsAsFactors = FALSE
)
differences <- list(GeneA = c(.4, 1, 1.1, 1.2, 1.3),
                    GeneB = c(1, 2, 3, 4, -.1),
                    GeneTiny = c(1, 1, 1, 1, 1.00001))
expression <- data.frame(GeneName = names(differences))
for (i in 1:5) {
  expression[[paste0("T", i)]] <- c(10, 20, 30) + i
  expression[[paste0("N", i)]] <- expression[[paste0("T", i)]] -
    vapply(differences, function(x) x[i], numeric(1))
}
make_plot <- function(matching = "required", mode = "within_plot", ...) {
  omix_gene_boxplots(expression, metadata, genes = names(differences),
    categories = c("Tumor", "Normal"), statistics_mode = mode,
    donor_matching = matching, image_dpi = 50, ...)
}
geom_index <- function(plot, geom) {
  which(vapply(plot$layers, function(layer) inherits(layer$geom, geom), logical(1)))
}
plot_labels <- function(plot) {
  idx <- geom_index(plot, "GeomText")
  if (!length(idx)) return(character())
  unlist(lapply(ggplot2::ggplot_build(plot)$data[idx], function(x) x$label))
}

paired <- make_plot(mode = "none")
unpaired <- make_plot(matching = "none", mode = "none")
p <- paired$plots$GeneA
u <- unpaired$plots$GeneA
stopifnot(
  identical(p$theme, u$theme),
  identical(p$labels$title, u$labels$title),
  identical(p$labels$x, u$labels$x),
  identical(p$labels$y, u$labels$y),
  identical(p$scales$get_scales("colour")$palette(2),
            u$scales$get_scales("colour")$palette(2)),
  identical(vapply(p$layers, function(x) class(x$geom)[1L], character(1)),
            vapply(u$layers, function(x) class(x$geom)[1L], character(1))),
  isTRUE(all.equal(ggplot2::ggplot_build(p)$data[[1]], ggplot2::ggplot_build(u)$data[[1]])),
  !length(geom_index(p, "GeomSegment")),
  !length(plot_labels(p))
)
custom_paired <- make_plot(mode = "none", colors = c("Green", "Purple"), plot_width = .4)
custom_unpaired <- make_plot(matching = "none", mode = "none", colors = c("Green", "Purple"), plot_width = .4)
stopifnot(
  identical(custom_paired$plots$GeneA$scales$get_scales("colour")$palette(2),
            custom_unpaired$plots$GeneA$scales$get_scales("colour")$palette(2)),
  identical(custom_paired$plots$GeneA$layers[[1]]$geom_params$width,
            custom_unpaired$plots$GeneA$layers[[1]]$geom_params$width)
)

nominal <- make_plot(statistical_method = "paired-t-test", pvalue_type = "nominal")
adjusted <- make_plot(statistical_method = "paired-t-test", pvalue_type = "adjusted")
unpaired_expression <- expression
for (sample in paste0("N", 1:5)) unpaired_expression[[sample]][1] <- unpaired_expression[[sample]][1] - 20
unpaired_significant <- omix_gene_boxplots(unpaired_expression, metadata,
  genes = names(differences), categories = c("Tumor", "Normal"),
  statistics_mode = "within_plot", donor_matching = "none", statistical_method = "t-test", image_dpi = 50)
for (result in list(nominal, unpaired_significant)) {
  annotation_plot <- result$plots$GeneA
  annotation_data <- ggplot2::ggplot_build(annotation_plot)$data
  bar <- annotation_data[[geom_index(annotation_plot, "GeomSegment")]]
  label <- annotation_data[[geom_index(annotation_plot, "GeomText")]]
  stopifnot(nrow(bar) == 1L, nrow(label) == 1L,
            isTRUE(all.equal(bar$linewidth, 0.6)),
            isTRUE(all.equal(label$size, 3.5)))
}
stopifnot(!identical(plot_labels(nominal$plots$GeneA), plot_labels(adjusted$plots$GeneA)))
stopifnot(nominal$statistics$p_value[nominal$statistics$gene == "GeneTiny"] < 2e-16,
          identical(plot_labels(nominal$plots$GeneTiny), "p < 0.001"),
          is.null(nominal$plots$GeneA$labels$subtitle))
for (result in list(nominal, adjusted)) {
  vals <- if (identical(result, nominal)) result$statistics$p_value else result$statistics$p_adj
  for (i in seq_along(differences)) {
    plot <- result$plots[[names(differences)[i]]]
    expected <- boxplot_asterisks(vals[i])
    stopifnot(length(geom_index(plot, "GeomSegment")) == 1L,
              identical(plot_labels(plot), expected),
              !any(grepl("p\\s*=\\s*<", plot_labels(plot))))
  }
}
wilcoxon <- make_plot(statistical_method = "paired-wilcoxon", pvalue_type = "nominal")
for (i in seq_along(differences)) {
  plot <- wilcoxon$plots[[names(differences)[i]]]
  expected <- boxplot_asterisks(wilcoxon$statistics$p_value[i])
  if (is.na(expected)) {
    stopifnot(!length(geom_index(plot, "GeomSegment")), !length(plot_labels(plot)))
  } else {
    stopifnot(length(geom_index(plot, "GeomSegment")) == 1L,
              identical(plot_labels(plot), expected))
  }
}
no_annotation <- make_plot(statistical_method = "paired-t-test", add_annotations = FALSE)
stopifnot(!length(geom_index(no_annotation$plots$GeneA, "GeomSegment")),
          !length(plot_labels(no_annotation$plots$GeneA)))

connected <- make_plot(mode = "none", connect_pairs = TRUE, show_pair_subtitle = TRUE)
plot <- connected$plots$GeneA
built <- ggplot2::ggplot_build(plot)
line <- built$data[[geom_index(plot, "GeomLine")]]
points <- built$data[[geom_index(plot, "GeomPoint")]]
coordinates <- function(x) sort(paste(sprintf("%.8f", x$x), sprintf("%.8f", x$y)))
stopifnot(
  identical(coordinates(line), coordinates(points)),
  identical(sort(points$y), sort(connected$data$value[connected$data$gene == "GeneA"])),
  identical(plot$labels$subtitle, "Donor-matched | 5 pairs")
)
long_title <- paste(rep("A long supplied title that should remain readable", 4), collapse = " ")
long <- make_plot(mode = "none", title = long_title)
stopifnot(grepl("\n", long$plots$GeneA$labels$title, fixed = TRUE),
          max(nchar(strsplit(long$plots$GeneA$labels$title, "\n", fixed = TRUE)[[1]])) <= 25L)
unbroken <- make_plot(mode = "none", title = paste(rep("X", 70L), collapse = ""))
stopifnot(max(nchar(strsplit(unbroken$plots$GeneA$labels$title, "\n", fixed = TRUE)[[1]])) <= 20L)

# Exercise file input, leading-zero tissue codes, output contracts, and the
# optional presentation controls through the public explicit-path CLI.
cli_dir <- tempfile("paired-boxplot-cli-")
dir.create(cli_dir)
cli_expression <- file.path(cli_dir, "expression.tsv")
cli_metadata <- file.path(cli_dir, "metadata.tsv")
cli_output <- file.path(cli_dir, "output")
utils::write.table(expression, cli_expression, sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(metadata, cli_metadata, sep = "\t", quote = FALSE, row.names = FALSE)
cli_log <- suppressWarnings(system2(
  file.path(R.home("bin"), "Rscript"),
  args = c(file.path(module_dir, "scripts", "run_gene_boxplots.R"),
           "--expression_table", shQuote(cli_expression), "--metadata_table", shQuote(cli_metadata),
           "--genes", "GeneA,GeneB,GeneTiny", "--categories", "Tumor,Normal",
           "--statistics_mode", "within_plot", "--donor_matching", "required",
           "--statistical_method", "paired-t-test", "--pvalue_type", "adjusted",
           "--connect_pairs", "true", "--show_pair_subtitle", "true",
           "--title", shQuote(long_title), "--image_dpi", "50", "--output_dir", shQuote(cli_output)),
  stdout = TRUE, stderr = TRUE
))
cli_status <- attr(cli_log, "status")
if (!is.null(cli_status) && cli_status != 0L) stop(paste(cli_log, collapse = "\n"))
expected_files <- c("gene_boxplot_statistics.csv", "gene_boxplot_expression_long.csv",
                    "gene_boxplot_run_summary.csv", "gene_boxplot_donor_pairs.csv",
                    "gene_boxplot_donor_selection_audit.csv", "gene_boxplot_donor_matching_summary.csv")
stopifnot(all(file.exists(file.path(cli_output, expected_files))),
          length(list.files(file.path(cli_output, "gene_boxplots"), pattern = "[.]png$")) == 3L)
cli_stats <- utils::read.csv(file.path(cli_output, "gene_boxplot_statistics.csv"))
cli_summary <- utils::read.csv(file.path(cli_output, "gene_boxplot_run_summary.csv"))
stopifnot(isTRUE(all.equal(cli_stats$p_value, adjusted$statistics$p_value, tolerance = 1e-10)),
          isTRUE(all.equal(cli_stats$p_adj, adjusted$statistics$p_adj, tolerance = 1e-10)),
          identical(cli_summary$pvalue_type, "adjusted"),
          isTRUE(cli_summary$show_pair_subtitle))
for (extension in c("csv", "tsv")) for (field in c("donor_id", "project_id")) {
  invalid_metadata <- metadata
  invalid_metadata[[field]][c(1, 6)] <- "NA"
  invalid_path <- file.path(cli_dir, paste0("invalid-", field, ".", extension))
  if (extension == "csv") utils::write.csv(invalid_metadata, invalid_path, row.names = FALSE, quote = FALSE)
  else utils::write.table(invalid_metadata, invalid_path, sep = "\t", row.names = FALSE, quote = FALSE)
  invalid_output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    args = c(file.path(module_dir, "scripts", "run_gene_boxplots.R"),
      "--expression_table", shQuote(cli_expression), "--metadata_table", shQuote(invalid_path),
      "--genes", "GeneA,GeneB,GeneTiny", "--categories", "Tumor,Normal",
      "--statistics_mode", "within_plot", "--donor_matching", "required",
      "--output_dir", shQuote(file.path(cli_dir, "invalid-output"))), stdout = TRUE, stderr = TRUE))
  stopifnot(!is.null(attr(invalid_output, "status")), attr(invalid_output, "status") != 0L,
            any(grepl("Missing or invalid matching identity", invalid_output)))
}
unlink(cli_dir, recursive = TRUE)

qa_dir <- Sys.getenv("OMIX_PLOT_QA_DIR", unset = "")
if (nzchar(qa_dir)) {
  dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(qa_dir, "paired-long-title.png"), long$plots$GeneA,
                  width = 5, height = 5.5, dpi = 140)
  ggplot2::ggsave(file.path(qa_dir, "paired-connected.png"), connected$plots$GeneA,
                  width = 5, height = 5.5, dpi = 140)
  ggplot2::ggsave(file.path(qa_dir, "unpaired-style.png"), unpaired$plots$GeneA,
                  width = 5, height = 5.5, dpi = 140)
  ggplot2::ggsave(file.path(qa_dir, "paired-significance.png"), nominal$plots$GeneA,
                  width = 5, height = 5.5, dpi = 140)
}
grDevices::dev.off()
message("Paired visual style, selected annotations, alignment and title wrapping passed")
