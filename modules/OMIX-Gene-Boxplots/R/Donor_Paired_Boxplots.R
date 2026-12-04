# Complete-panel matching of one observation per donor and selected group.
boxplot_pair_key <- function(project, donor) paste0(nchar(project), ":", project, donor)
boxplot_select_donor_pairs <- function(counts, metadata, sample_column, category_column,
                               genes, categories, min_samples, output_dir) {
  required <- c("donor_id", if ("project_id" %in% names(metadata)) "project_id")
  if (!"donor_id" %in% names(metadata)) stop("Donor matching requires donor_id metadata.")
  if (length(categories) != 2L || anyDuplicated(categories))
    stop("Donor matching requires exactly two distinct explicit categories.")
  project <- if ("project_id" %in% names(metadata)) as.character(metadata$project_id) else rep("", nrow(metadata))
  audit <- data.frame(sample_id = metadata[[sample_column]], donor_id = as.character(metadata$donor_id),
    project_id = project, category = metadata[[category_column]], reason = "outside_requested_categories")
  requested <- which(audit$category %in% categories)
  if (!length(requested)) stop("No samples in the requested matching categories.")
  m <- audit[requested, , drop = FALSE]
  for (field in required) {
    if (anyNA(m[[field]]) || any(!nzchar(trimws(m[[field]]))) ||
        any(toupper(trimws(m[[field]])) == "NA") || any(grepl("[\t\r\n]", m[[field]])))
      stop("Missing or invalid matching identity: ", field)
  }
  m$pair_key <- boxplot_pair_key(m$project_id, m$donor_id)
  # Eligibility precedes intersection. Keep a common complete panel in both tissues.
  expression <- as.matrix(counts[genes, m$sample_id, drop = FALSE])
  complete <- colSums(!is.finite(expression)) == 0L
  audit$reason[requested] <- ifelse(complete, "unmatched_donor", "incomplete_requested_gene_panel")
  eligible <- m[complete, , drop = FALSE]
  if (anyDuplicated(eligible[, c("pair_key", "category")]))
    stop("Multiple eligible samples per donor/group: supply a documented sample-selection policy before matching.")
  first <- eligible[eligible$category == categories[1], , drop = FALSE]
  second <- eligible[eligible$category == categories[2], , drop = FALSE]
  donors <- sort(intersect(first$pair_key, second$pair_key))
  first <- first[match(donors, first$pair_key), , drop = FALSE]
  second <- second[match(donors, second$pair_key), , drop = FALSE]
  pairs <- data.frame(project_id = first$project_id, donor_id = first$donor_id,
    group1_sample_id = first$sample_id, group2_sample_id = second$sample_id,
    group1_category = first$category, group2_category = second$category)
  selected <- c(pairs$group1_sample_id, pairs$group2_sample_id)
  audit$reason[audit$sample_id %in% selected] <- "selected"
  write <- function(x, file) utils::write.csv(x, file.path(output_dir, file), row.names = FALSE)
  write(pairs, "gene_boxplot_donor_pairs.csv")
  write(audit, "gene_boxplot_donor_selection_audit.csv")
  summary <- do.call(rbind, lapply(categories, function(g) data.frame(
    category = g, donor_matching = "required", policy = "two_group_complete_panel_v1",
    candidate_samples = sum(m$category == g), eligible_samples = sum(eligible$category == g),
    selected_samples = sum(audit$category == g & audit$reason == "selected"), matched_donors = length(donors),
    unmatched_samples = sum(audit$category == g & audit$reason == "unmatched_donor"),
    incomplete_panel_samples = sum(audit$category == g & audit$reason == "incomplete_requested_gene_panel"),
    duplicate_policy = "error_on_multiple_eligible_samples", inference = "matched_two_group_expression_comparison")))
  write(summary, "gene_boxplot_donor_matching_summary.csv")
  if (length(donors) < min_samples) stop("Too few complete donor pairs; unmatched analysis is not substituted.")
  result <- metadata[metadata[[sample_column]] %in% selected, , drop = FALSE]
  result$.pair_key <- boxplot_pair_key(if ("project_id" %in% names(result)) as.character(result$project_id) else "", as.character(result$donor_id))
  result
}

omix_donor_paired_boxplots <- function(expression_table, metadata, genes,
    gene_column, sample_column, category_column, categories, statistics_mode,
    method, p_adjust_method, pvalue_type, minimum_samples, plot_type, title,
    y_axis_label, colors, connect_pairs, output_dir, image_width, image_height, image_dpi,
    show_pair_subtitle = FALSE, renderer_overrides = list(), export_png = TRUE) {
  if (!method %in% c("paired-wilcoxon", "paired-t-test"))
    stop("Donor-matched mode requires paired-wilcoxon or paired-t-test; independent tests are not substituted")
  if (!statistics_mode %in% c("within_plot", "none"))
    stop("Donor-matched mode cannot annotate precomputed DEG results")
  if (!p_adjust_method %in% stats::p.adjust.methods) stop("Invalid p_adjust_method")
  if (length(minimum_samples) != 1L || !is.finite(minimum_samples) || minimum_samples < 2 || minimum_samples != as.integer(minimum_samples))
    stop("minimum_samples_per_category must be an integer >= 2")
  if (!all(c(sample_column, category_column, "donor_id") %in% names(metadata)))
    stop("Matching requires sample, category and donor_id metadata")
  for (field in c(sample_column, category_column)) {
    if (anyNA(metadata[[field]]) || any(!nzchar(trimws(as.character(metadata[[field]]))))) stop("Missing sample/category identity")
    metadata[[field]] <- as.character(metadata[[field]])
  }
  if (anyDuplicated(metadata[[sample_column]])) stop("Duplicate sample metadata rows")
  if (is.null(genes) || !length(genes) || anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes)) stop("Supply unique explicit genes")
  if (!gene_column %in% names(expression_table)) stop("Missing gene column")
  ids <- as.character(expression_table[[gene_column]])
  if (anyNA(ids) || anyDuplicated(ids)) stop("Matched analysis requires unique gene rows; aggregation is not allowed")
  if (!all(genes %in% ids)) stop("Requested genes missing from expression matrix")
  samples <- metadata[[sample_column]]
  if (!all(samples %in% names(expression_table))) stop("Metadata sample missing from expression matrix")
  if (!all(vapply(expression_table[samples], is.numeric, logical(1)))) stop("Expression must be numeric")
  if (anyDuplicated(names(expression_table))) stop("Duplicate expression column names")
  counts <- as.matrix(expression_table[match(genes, ids), samples, drop = FALSE])
  rownames(counts) <- genes
  persistent <- !is.null(output_dir) && nzchar(output_dir)
  out <- if (persistent) output_dir else tempfile("paired-boxplots-")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (!persistent) on.exit(unlink(out, recursive = TRUE), add = TRUE)
  selected <- boxplot_select_donor_pairs(counts, metadata, sample_column, category_column,
    genes, categories, minimum_samples, out)
  donors <- sort(unique(selected$.pair_key))
  first <- selected[selected[[category_column]] == categories[1], , drop = FALSE]
  second <- selected[selected[[category_column]] == categories[2], , drop = FALSE]
  first <- first[match(donors, first$.pair_key), , drop = FALSE]
  second <- second[match(donors, second$.pair_key), , drop = FALSE]
  long <- do.call(rbind, lapply(genes, function(g) data.frame(
    gene = g, sample = c(first[[sample_column]], second[[sample_column]]),
    donor_id = rep(as.character(first$donor_id), 2),
    project_id = rep(if ("project_id" %in% names(first)) as.character(first$project_id) else rep("", length(donors)), 2),
    pair_id = rep(donors, 2),
    category = rep(categories, each = length(donors)),
    value = as.numeric(counts[g, c(first[[sample_column]], second[[sample_column]])]),
    stringsAsFactors = FALSE)))
  long$category <- factor(long$category, levels = categories)
  statistics <- do.call(rbind, lapply(genes, function(g) {
    x <- as.numeric(counts[g, first[[sample_column]]]);y <- as.numeric(counts[g, second[[sample_column]]]);d <- x-y
    status <- if (statistics_mode == "none") "not_requested" else if (all(d == 0)) "all_zero_differences" else "complete"
    p <- statistic <- NA_real_;warnings <- character();test_method <- method
    if (status == "complete") {
      test <- tryCatch(withCallingHandlers(
        if (method == "paired-t-test") stats::t.test(x, y, paired = TRUE, alternative = "two.sided") else
          stats::wilcox.test(x, y, paired = TRUE, alternative = "two.sided", exact = FALSE, correct = TRUE),
        warning = function(w) {warnings <<- c(warnings, conditionMessage(w));invokeRestart("muffleWarning")}),
        error = function(e) e)
      if (inherits(test, "error")) {status <- "not_estimable";warnings <- c(warnings, conditionMessage(test))} else {
        p <- test$p.value;statistic <- unname(test$statistic);test_method <- test$method
        if (!is.finite(p)) {status <- "not_estimable";p <- NA_real_}
      }
    }
    data.frame(gene = g, group1 = categories[1], group2 = categories[2],
      donor_matching = "required", n_pairs = length(d), n_nonzero_differences = sum(d != 0),
      mean_paired_difference = mean(d), median_paired_difference = stats::median(d),
      difference_direction = "group1_minus_group2", method = if (statistics_mode == "none") "none" else test_method,
      alternative = "two.sided", statistic = statistic, p_value = p, status = status,
      warnings = paste(unique(warnings), collapse = "; "), stringsAsFactors = FALSE)
  }))
  statistics$p_adj <- stats::p.adjust(statistics$p_value, method = p_adjust_method, n = length(genes))
  statistics$p_adjust_method <- p_adjust_method
  statistics$adjustment_family <- "requested_genes_one_paired_contrast"
  statistics$n_tests_in_family <- if (statistics_mode == "none") 0L else length(genes)
  statistics$n_estimable_tests <- sum(is.finite(statistics$p_value))
  # Reuse the canonical visual core; paired statistics are supplied only for
  # annotation and do not trigger an independent statistical test.
  boxplot_load_packages()
  common <- intersect(names(formals(gene_boxplot_core)), names(formals(gene_boxplot_with_stats)))
  render_args <- lapply(formals(gene_boxplot_with_stats)[common], eval,
                        envir = environment(gene_boxplot_with_stats))
  allowed_overrides <- setdiff(common, c("categories", "plot_type", "title", "y_axis_title", "return_full"))
  allowed_overrides <- c(allowed_overrides, "font_scaling", "panel_width_inches")
  if (length(renderer_overrides) && (is.null(names(renderer_overrides)) ||
      any(!nzchar(names(renderer_overrides))) || anyDuplicated(names(renderer_overrides)))) {
    stop("Matched plot controls must be uniquely named")
  }
  unknown <- setdiff(names(renderer_overrides), allowed_overrides)
  if (length(unknown)) stop("Unsupported matched plot control(s): ", paste(unknown, collapse = ", "))
  if (!is.null(colors) && "colors_to_use" %in% names(renderer_overrides))
    stop("Supply only colors or colors_to_use, not both")
  font_scaling <- if ("font_scaling" %in% names(renderer_overrides)) renderer_overrides$font_scaling else "none"
  panel_width <- if ("panel_width_inches" %in% names(renderer_overrides)) renderer_overrides$panel_width_inches else 4.5
  font_scaling <- match.arg(font_scaling, c("none", "match_anova"))
  renderer_overrides[c("font_scaling", "panel_width_inches")] <- NULL
  render_args[names(renderer_overrides)] <- renderer_overrides
  if (!is.null(colors)) render_args$colors_to_use <- colors
  if (identical(font_scaling, "match_anova")) {
    sizes <- boxplot_compute_font_sizes(length(categories), panel_width_inches = panel_width)
    render_args[names(sizes)] <- sizes
  }
  plot_statistics <- data.frame(
    gene = statistics$gene, group1 = statistics$group1, group2 = statistics$group2,
    p_adj = if (identical(pvalue_type, "adjusted")) statistics$p_adj else statistics$p_value,
    stringsAsFactors = FALSE
  )
  subtitle <- if (isTRUE(show_pair_subtitle)) paste0(
    "Donor-matched | ", length(donors), " pairs",
    if (statistics_mode == "none") "" else if (method == "paired-t-test") " | Paired t-test" else " | Paired Wilcoxon"
  ) else NULL
  render_args <- c(render_args, list(
    df_long = long, stats_all = plot_statistics, letters_all = NULL,
    valid_categories = categories, statistical_method_label = method,
    genes_requested = genes, connect_donor_pairs = connect_pairs,
    paired_subtitle = subtitle, title_wrap_width = max(12L, floor(image_width * 4)),
    draw_on_device = FALSE
  ))
  render_args$categories <- categories
  render_args$plot_type <- omix_plot_type_to_legacy(plot_type)
  render_args$title <- title
  render_args$y_axis_title <- y_axis_label
  render_args$return_full <- TRUE
  rendered <- do.call(gene_boxplot_core, render_args)
  plots <- rendered$plots
  if (persistent && export_png) {
    dir.create(file.path(out,"gene_boxplots"), showWarnings = FALSE)
    filenames <- paste0(sprintf("%03d", seq_along(genes)), "_", omix_safe_filename(genes), ".png")
    for (i in seq_along(plots)) ggplot2::ggsave(file.path(out,"gene_boxplots",filenames[i]), plots[[i]], width=image_width, height=image_height, dpi=image_dpi)
  }
  utils::write.csv(statistics,file.path(out,"gene_boxplot_statistics.csv"),row.names=FALSE)
  utils::write.csv(long,file.path(out,"gene_boxplot_expression_long.csv"),row.names=FALSE)
  utils::write.csv(data.frame(statistics_mode=statistics_mode, donor_matching="required",
    matching_policy="two_group_complete_panel_v1", statistical_method=if(statistics_mode=="none") "none" else method,
    duplicate_aggregation="error", genes_plotted=length(genes),samples_included=2*length(donors),
    matched_donors=length(donors),categories=paste(categories,collapse=","),connect_pairs=connect_pairs,
    show_pair_subtitle=show_pair_subtitle, pvalue_type=pvalue_type),
    file.path(out,"gene_boxplot_run_summary.csv"),row.names=FALSE)
  output_files <- if (persistent) list(
    output_dir = out,
    plot_directory = file.path(out, "gene_boxplots"),
    statistics = file.path(out, "gene_boxplot_statistics.csv"),
    expression_long = file.path(out, "gene_boxplot_expression_long.csv"),
    summary = file.path(out, "gene_boxplot_run_summary.csv"),
    donor_pairs = file.path(out, "gene_boxplot_donor_pairs.csv"),
    donor_selection_audit = file.path(out, "gene_boxplot_donor_selection_audit.csv"),
    donor_matching_summary = file.path(out, "gene_boxplot_donor_matching_summary.csv")
  ) else list()
  invisible(list(data=long,statistics=statistics,plots=plots,categories=categories,
    render_context=rendered$render_context,
    output_files=output_files,donor_matching="required"))
}
