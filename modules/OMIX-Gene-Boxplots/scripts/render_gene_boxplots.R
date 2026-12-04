#!/usr/bin/env Rscript
# Render a new figure version from saved results; no statistical fits.
suppressPackageStartupMessages(library(optparse))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "..", "R", "OMIX_Gene_Boxplots.R"))
options <- list(
  make_option("--bundle_dir", type = "character", help = "Saved figure_bundle directory"),
  make_option("--output_dir", type = "character", help = "New empty figure-version directory"),
  make_option("--settings", type = "character", default = "", help = "Partial aesthetic-update JSON"),
  make_option("--describe_settings", action = "store_true", default = FALSE,
              help = "Print the machine-readable settings schema and exit")
)
opt <- parse_args(OptionParser(option_list = options))
if (isTRUE(opt$describe_settings)) {
  omix_figure_json()
  cat(jsonlite::toJSON(omix_figure_settings_schema(), auto_unbox = TRUE, pretty = TRUE), "\n")
} else {
  if (is.null(opt$bundle_dir) || is.null(opt$output_dir)) stop("Supply --bundle_dir and --output_dir")
  result <- omix_render_gene_boxplots(opt$bundle_dir, opt$output_dir,
                                    if (nzchar(opt$settings)) opt$settings else NULL)
  message("Rendered ", length(result$plots), " figures; bundle: ", result$bundle)
}
