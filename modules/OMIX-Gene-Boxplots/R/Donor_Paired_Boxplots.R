# Donor matching policy adapted from multi-correlation-analysis commit 2dc56bf.
# Versioned TCGA policy; not a generic repeated-measures model.
boxplot_select_donor_pairs <- function(counts, metadata, sample_column, category_column,
                               genes, categories, min_samples, output_dir) {
  required <- c("donor_id", "project_id", "sample_type_code")
  if (!all(required %in% names(metadata))) stop("Donor matching requires donor_id, project_id and sample_type_code metadata.")
  if (length(categories) != 2L || any(tolower(categories) == "all") || anyDuplicated(categories))
    stop("Donor matching requires exactly two explicit tissue categories; pooling is not allowed.")
  audit <- data.frame(sample_id = metadata[[sample_column]], donor_id = as.character(metadata$donor_id),
    project_id = as.character(metadata$project_id), category = metadata[[category_column]],
    sample_type_code = as.character(metadata$sample_type_code), reason = "outside_requested_categories")
  requested <- which(audit$category %in% categories)
  if (!length(requested)) stop("No samples in the requested matching categories.")
  m <- audit[requested, , drop = FALSE]
  for (field in required) {
    if (anyNA(m[[field]]) || any(!nzchar(trimws(m[[field]]))) || any(grepl("[\t\r\n]", m[[field]])))
      stop("Missing or invalid matching identity: ", field)
  }
  if (length(unique(m$project_id)) != 1L) stop("Donor matching requires one project/cohort.")
  codes <- lapply(categories, function(g) unique(m$sample_type_code[m$category == g]))
  if (any(lengths(codes) != 1L) || !setequal(unlist(codes), c("01", "11")))
    stop("Matching categories must map uniquely to primary tumor (01) and solid-tissue normal (11).")
  # Eligibility precedes intersection. Keep a common complete panel in both tissues.
  expression <- as.matrix(counts[genes, m$sample_id, drop = FALSE])
  complete <- colSums(!is.finite(expression)) == 0L
  audit$reason[requested] <- ifelse(complete, "unmatched_donor", "incomplete_requested_gene_panel")
  eligible <- m[complete, , drop = FALSE]
  if (anyDuplicated(eligible[, c("donor_id", "sample_type_code")]))
    stop("Multiple eligible samples per donor/tissue: supply a documented sample-selection policy before matching.")
  tumor <- eligible[eligible$sample_type_code == "01", , drop = FALSE]
  normal <- eligible[eligible$sample_type_code == "11", , drop = FALSE]
  donors <- sort(intersect(tumor$donor_id, normal$donor_id))
  tumor <- tumor[match(donors, tumor$donor_id), , drop = FALSE]
  normal <- normal[match(donors, normal$donor_id), , drop = FALSE]
  pairs <- data.frame(project_id = tumor$project_id, donor_id = donors,
    tumor_sample_id = tumor$sample_id, normal_sample_id = normal$sample_id,
    tumor_category = tumor$category, normal_category = normal$category)
  selected <- c(pairs$tumor_sample_id, pairs$normal_sample_id)
  audit$reason[audit$sample_id %in% selected] <- "selected"
  write <- function(x, file) utils::write.csv(x, file.path(output_dir, file), row.names = FALSE)
  write(pairs, "gene_boxplot_donor_pairs.csv")
  write(audit, "gene_boxplot_donor_selection_audit.csv")
  summary <- do.call(rbind, lapply(categories, function(g) data.frame(
    category = g, donor_matching = "required", policy = "tcga_primary_solid_normal_complete_panel_v1",
    candidate_samples = sum(m$category == g), eligible_samples = sum(eligible$category == g),
    selected_samples = sum(audit$category == g & audit$reason == "selected"), matched_donors = length(donors),
    unmatched_samples = sum(audit$category == g & audit$reason == "unmatched_donor"),
    incomplete_panel_samples = sum(audit$category == g & audit$reason == "incomplete_requested_gene_panel"),
    duplicate_policy = "error_on_multiple_eligible_samples", inference = "matched_two_tissue_expression_comparison")))
  write(summary, "gene_boxplot_donor_matching_summary.csv")
  if (length(donors) < min_samples) stop("Too few complete donor pairs; unmatched analysis is not substituted.")
  metadata[metadata[[sample_column]] %in% selected, , drop = FALSE]
}

omix_donor_paired_boxplots <- function(expression_table, metadata, genes,
    gene_column, sample_column, category_column, categories, statistics_mode,
    method, p_adjust_method, pvalue_type, minimum_samples, plot_type, title,
    y_axis_label, colors, connect_pairs, output_dir, image_width, image_height, image_dpi) {
  if (!method %in% c("paired-wilcoxon", "paired-t-test"))
    stop("Donor-matched mode requires paired-wilcoxon or paired-t-test; independent tests are not substituted")
  if (!statistics_mode %in% c("within_plot", "none"))
    stop("Donor-matched mode cannot annotate precomputed DEG results")
  if (!p_adjust_method %in% stats::p.adjust.methods) stop("Invalid p_adjust_method")
  if (length(minimum_samples) != 1L || !is.finite(minimum_samples) || minimum_samples < 2 || minimum_samples != as.integer(minimum_samples))
    stop("minimum_samples_per_category must be an integer >= 2")
  if (!all(c(sample_column, category_column, "donor_id", "project_id", "sample_type_code") %in% names(metadata)))
    stop("Matching requires sample, category, donor_id, project_id and sample_type_code metadata")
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
  counts <- as.matrix(expression_table[, samples, drop = FALSE]);rownames(counts) <- ids
  persistent <- !is.null(output_dir) && nzchar(output_dir)
  out <- if (persistent) output_dir else tempfile("paired-boxplots-")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (!persistent) on.exit(unlink(out, recursive = TRUE), add = TRUE)
  selected <- boxplot_select_donor_pairs(counts, metadata, sample_column, category_column,
    genes, categories, minimum_samples, out)
  donors <- sort(unique(as.character(selected$donor_id)))
  first <- selected[selected[[category_column]] == categories[1], , drop = FALSE]
  second <- selected[selected[[category_column]] == categories[2], , drop = FALSE]
  first <- first[match(donors, first$donor_id), , drop = FALSE]
  second <- second[match(donors, second$donor_id), , drop = FALSE]
  long <- do.call(rbind, lapply(genes, function(g) data.frame(
    gene = g, sample = c(first[[sample_column]], second[[sample_column]]),
    donor_id = rep(donors, 2), project_id = rep(as.character(first$project_id), 2),
    sample_type_code = c(first$sample_type_code, second$sample_type_code),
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
  palette <- if (is.null(colors)) c("#D55E00", "#0072B2") else {
    if (length(colors) != 2L) stop("Matched plots need exactly two named colors")
    unname(boxplot_get_colorlist()[colors])
  }
  names(palette) <- categories
  plots <- lapply(seq_along(genes), function(i) {
    g <- genes[i];sub <- long[long$gene == g, ];st <- statistics[i, ]
    # Identical deterministic horizontal offsets for both observations of a donor.
    # Lines therefore meet the plotted points exactly; no vertical jitter.
    sub$x <- as.integer(sub$category) + seq(-.10, .10, length.out = length(donors))[match(sub$donor_id, donors)]
    subtitle <- paste0("Donor-matched | ", length(donors), " pairs")
    if (statistics_mode != "none") {
      val <- if (pvalue_type == "adjusted") st$p_adj else st$p_value
      subtitle <- paste0(subtitle, "\n", if (method == "paired-t-test") "Paired t-test" else "Paired Wilcoxon",
        " | ", if (is.finite(val)) paste0(if (pvalue_type == "adjusted") paste0(p_adjust_method, " adjusted p=") else "p=", format.pval(val, digits=3)) else st$status)
    }
    plot <- ggplot2::ggplot(sub, ggplot2::aes(x = as.integer(category), y = value, group = category, fill = category))
    if (plot_type == "box") plot <- plot + ggplot2::geom_boxplot(width=.5, alpha=.25, outlier.shape=NA) else
      plot <- plot + ggplot2::geom_violin(width=.65, alpha=.25, trim=FALSE)
    if (connect_pairs) plot <- plot + ggplot2::geom_line(ggplot2::aes(x=x, group=donor_id), color="grey55", alpha=.25, linewidth=.35)
    plot + ggplot2::geom_point(ggplot2::aes(x=x, color=category), size=1.6, alpha=.65) +
      ggplot2::scale_fill_manual(values=palette) + ggplot2::scale_color_manual(values=palette) +
      ggplot2::scale_x_continuous(breaks=1:2, labels=categories) +
      ggplot2::labs(title=if (title == "auto") g else title, subtitle=subtitle, x=NULL,
        y=if (y_axis_label == "auto") "Normalized expression" else y_axis_label) +
      ggplot2::theme_bw(base_size=12) + ggplot2::theme(legend.position="none", plot.subtitle=ggplot2::element_text(size=10))
  });names(plots) <- genes
  dir.create(file.path(out,"gene_boxplots"), showWarnings = FALSE)
  filenames <- paste0(sprintf("%03d", seq_along(genes)), "_", omix_safe_filename(genes), ".png")
  for (i in seq_along(plots)) ggplot2::ggsave(file.path(out,"gene_boxplots",filenames[i]), plots[[i]], width=image_width, height=image_height, dpi=image_dpi)
  utils::write.csv(statistics,file.path(out,"gene_boxplot_statistics.csv"),row.names=FALSE)
  utils::write.csv(long,file.path(out,"gene_boxplot_expression_long.csv"),row.names=FALSE)
  utils::write.csv(data.frame(statistics_mode=statistics_mode, donor_matching="required",
    matching_policy="tcga_primary_solid_normal_complete_panel_v1", statistical_method=if(statistics_mode=="none") "none" else method,
    duplicate_aggregation="error", genes_plotted=length(genes),samples_included=2*length(donors),
    matched_donors=length(donors),categories=paste(categories,collapse=","),connect_pairs=connect_pairs),
    file.path(out,"gene_boxplot_run_summary.csv"),row.names=FALSE)
  invisible(list(data=long,statistics=statistics,plots=plots,categories=categories,
    output_files=list(output_dir=if(persistent) out else NULL),donor_matching="required"))
}
