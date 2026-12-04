# Versioned figure editing from recorded plotting inputs and statistics.
# This file performs no statistical fitting or donor selection.
.omix_figure_source_dir <- dirname(normalizePath(sys.frame(1L)$ofile))
.omix_figure_source_hashes <- as.list(setNames(unname(tools::md5sum(file.path(
  .omix_figure_source_dir, c("Boxplot_with_Stats.R", "Figure_Rendering.R")))),
  c("Boxplot_with_Stats.R", "Figure_Rendering.R")))

omix_figure_controls <- function() {
  positive <- list(type = "number", exclusiveMinimum = 0)
  nonnegative <- list(type = "number", minimum = 0)
  text <- list(type = "string")
  boolean <- list(type = "boolean")
  choice <- function(x) list(type = "string", enum = x)
  controls <- list(
    font_family = choice(c("sans", "serif", "mono")),
    x_axis_text_size = positive, y_axis_text_size = positive,
    x_axis_title_size = positive, y_axis_title_size = positive,
    title_size = positive, legend_text_size = positive, legend_title_size = positive,
    annotation_text_size = positive, annotation_line_width = nonnegative,
    title = text, x_axis_title = text, y_axis_title = text, legend_title = text,
    title_face = choice(c("plain", "bold", "italic", "bold.italic")),
    legend_position = choice(c("right", "left", "top", "bottom", "none")),
    show_x_axis_text = boolean, show_y_axis_text = boolean, add_annotations = boolean,
    dot_size = positive, plot_width = positive, jitter_width = nonnegative,
    jitter_height = nonnegative, connect_pairs = boolean,
    point_alpha = list(type = "number", minimum = 0, maximum = 1),
    donor_line_alpha = list(type = "number", minimum = 0, maximum = 1),
    donor_line_width = nonnegative,
    x_axis_text_angle = list(type = "number", minimum = -180, maximum = 180),
    group_colors = list(type = "object", minProperties = 1,
                        additionalProperties = list(type = "string")),
    image_width = positive, image_height = positive,
    image_dpi = list(type = "integer", minimum = 1),
    image_format = choice(c("png", "pdf", "svg", "tiff"))
  )
  controls$annotation_text_size$description <- paste(
    "Legacy renderer size: pairwise labels use 0.5 times this value in mm;",
    "compact letters use 0.8 times this value in mm.")
  controls$font_family$description <- "Portable font family; the concrete font depends on the runtime."
  controls$group_colors$description <- "Partial map keyed by original group identities, preserving unmentioned colors."
  controls$image_width$description <- controls$image_height$description <- "Image dimension in inches."
  controls
}

omix_figure_settings_schema <- function() {
  settings <- list(type = "object", additionalProperties = FALSE,
                   properties = omix_figure_controls())
  list(`$schema` = "http://json-schema.org/draft-07/schema#", type = "object",
       additionalProperties = FALSE, required = list("schema_version"),
       properties = list(schema_version = list(type = "integer", const = 1),
                         global = settings,
                         genes = list(type = "object", additionalProperties = settings)))
}

omix_figure_json <- function() {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Figure editing requires jsonlite")
}

omix_figure_object <- function(x, label) {
  if (!is.list(x) || (length(x) && (is.null(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))))
    stop(label, " must be a JSON object with unique, nonempty names")
}

omix_figure_validate_controls <- function(x) {
  omix_figure_object(x, "Settings")
  controls <- omix_figure_controls()
  unknown <- setdiff(names(x), names(controls))
  if (length(unknown)) stop("Unsupported figure setting(s): ", paste(unknown, collapse = ", "))
  for (name in names(x)) {
    v <- x[[name]]; spec <- controls[[name]]
    if (spec$type == "object") {
      omix_figure_object(v, name)
      if (!length(v) || !all(vapply(v, function(z) is.character(z) && length(z) == 1L && !is.na(z), logical(1))))
        stop(name, " must map group names to colors")
      tryCatch(grDevices::col2rgb(unlist(v)), error = function(e) stop("Invalid group color"))
      next
    }
    good <- length(v) == 1L && !is.null(v) && !anyNA(v) && switch(spec$type,
      string = is.character(v), boolean = is.logical(v),
      number = is.numeric(v) && is.finite(v),
      integer = is.numeric(v) && is.finite(v) && v == floor(v), FALSE)
    if (!good) stop("Invalid value for figure setting: ", name)
    if ((!is.null(spec$minimum) && v < spec$minimum) ||
        (!is.null(spec$exclusiveMinimum) && v <= spec$exclusiveMinimum) ||
        (!is.null(spec$maximum) && v > spec$maximum) ||
        (!is.null(spec$enum) && !v %in% spec$enum)) stop("Out-of-range figure setting: ", name)
  }
  invisible(x)
}

omix_read_figure_settings <- function(settings = NULL) {
  if (is.null(settings) || (is.character(settings) && length(settings) == 1L && !nzchar(settings)))
    return(list(schema_version = 1L))
  if (is.character(settings) && length(settings) == 1L) {
    omix_figure_json()
    settings <- jsonlite::fromJSON(settings, simplifyVector = FALSE)
  }
  omix_figure_object(settings, "Figure settings")
  if (length(setdiff(names(settings), c("schema_version", "global", "genes"))) ||
      !identical(as.numeric(settings$schema_version), 1)) stop("Unsupported figure settings document")
  if (!is.null(settings$global)) omix_figure_validate_controls(settings$global)
  if (!is.null(settings$genes)) {
    omix_figure_object(settings$genes, "genes")
    lapply(settings$genes, omix_figure_validate_controls)
  }
  settings
}

omix_figure_defaults <- function(context, width, height, dpi) {
  names_to_copy <- intersect(names(omix_figure_controls()), names(context))
  settings <- context[names_to_copy]
  settings$font_family <- "sans"
  settings$connect_pairs <- context$connect_donor_pairs
  settings$point_alpha <- 1
  settings$donor_line_alpha <- 0.4
  settings$donor_line_width <- 0.35
  settings$x_axis_text_angle <- 45
  # Resolve the current palette to an explicit, named color map.
  colors <- boxplot_make_palette(levels(context$df_long$category), context$palette,
                                  context$use_custom_colors, context$colors_to_use)
  colors <- colors[levels(context$df_long$category)]
  settings$group_colors <- as.list(colors)
  settings$image_width <- width; settings$image_height <- height
  settings$image_dpi <- dpi; settings$image_format <- "png"
  settings
}

omix_figure_merge <- function(old, patch) {
  for (key in names(patch)) {
    if (key == "group_colors") {
      bad <- setdiff(names(patch[[key]]), names(old[[key]]))
      if (length(bad)) stop("Unknown group color label(s): ", paste(bad, collapse = ", "))
      old[[key]][names(patch[[key]])] <- patch[[key]]
    } else old[key] <- patch[key]
  }
  old
}

omix_figure_apply_patch <- function(effective, patch) {
  unknown <- setdiff(names(patch$genes), names(effective))
  if (length(unknown)) stop("Unknown figure gene(s): ", paste(unknown, collapse = ", "))
  lapply(setNames(names(effective), names(effective)), function(gene) {
    s <- omix_figure_merge(effective[[gene]], patch$global)
    omix_figure_merge(s, patch$genes[[gene]])
  })
}

omix_render_figure <- function(context, settings, gene) {
  omix_figure_validate_controls(settings)
  args <- context
  args$df_long <- args$df_long[args$df_long$gene == gene, , drop = FALSE]
  if (!nrow(args$df_long)) stop("Gene absent from saved plotting data: ", gene)
  if (settings$connect_pairs && !all(c("pair_id", "donor_id") %in% names(args$df_long)))
    stop("Connecting lines require recorded donor pairs")
  copy <- intersect(names(settings), names(args))
  args[copy] <- settings[copy]
  args$connect_donor_pairs <- settings$connect_pairs
  args$title_wrap_width <- max(12L, floor(settings$image_width * 4))
  args$draw_on_device <- FALSE; args$return_full <- TRUE
  plot <- do.call(gene_boxplot_core, args)$plots[[gene]]
  plot <- plot + ggplot2::theme(text = ggplot2::element_text(family = settings$font_family),
    axis.text.x = if (settings$show_x_axis_text)
      ggplot2::element_text(angle = settings$x_axis_text_angle) else ggplot2::element_blank())
  colors <- unlist(settings$group_colors)
  color_scale <- plot$scales$get_scales("colour")
  fill_scale <- plot$scales$get_scales("fill")
  plot <- suppressMessages(plot + ggplot2::scale_color_manual(values = colors,
    name = color_scale$name, labels = color_scale$labels) +
    ggplot2::scale_fill_manual(values = colors, name = fill_scale$name, labels = fill_scale$labels))
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (inherits(layer$geom, "GeomText")) layer$aes_params$family <- settings$font_family
    if (inherits(layer$geom, "GeomPoint")) layer$aes_params$alpha <- settings$point_alpha
    if (inherits(layer$geom, "GeomLine")) {
      layer$aes_params$alpha <- settings$donor_line_alpha
      layer$aes_params$linewidth <- settings$donor_line_width
    }
    # A fresh position object prevents one figure edit from changing another.
    if (inherits(layer$position, "PositionJitter")) layer$position <- ggplot2::position_jitter(
      width = settings$jitter_width, height = settings$jitter_height, seed = 1L)
    plot$layers[[i]] <- layer
  }
  plot
}

omix_figure_plain <- function(x) {
  if (is.function(x) || is.environment(x) || is.language(x) || isS4(x)) return(FALSE)
  if (is.list(x)) return(all(vapply(x, omix_figure_plain, logical(1))))
  is.null(x) || is.atomic(x)
}

omix_write_figure_version <- function(context, statistics, effective, output_dir, parent = NULL,
                                      context_source = NULL, analysis_summary = NULL) {
  omix_figure_json()
  bundle <- file.path(output_dir, "figure_bundle")
  if (dir.exists(bundle)) stop("Figure bundle already exists; choose a new output directory")
  if (!omix_figure_plain(context) || !omix_figure_plain(statistics)) stop("Invalid rendering context")
  # Render all requested settings before creating the output bundle.
  plots <- lapply(setNames(names(effective), names(effective)), function(gene)
    omix_render_figure(context, effective[[gene]], gene))
  dir.create(bundle, recursive = TRUE, showWarnings = FALSE)
  context_file <- file.path(bundle, "context.json")
  if (is.null(context_source)) writeLines(jsonlite::serializeJSON(
    list(renderer_args = context, analysis_statistics = statistics,
         analysis_summary = analysis_summary), digits = 17), context_file)
  else if (!file.copy(context_source, context_file)) stop("Could not preserve original context")
  settings_file <- file.path(bundle, "settings.json")
  jsonlite::write_json(list(schema_version = 1L, genes = effective), settings_file,
                       auto_unbox = TRUE, pretty = TRUE, null = "null", digits = 17)
  dir.create(file.path(output_dir, "gene_boxplots"), showWarnings = FALSE)
  files <- character(length(plots))
  for (i in seq_along(plots)) {
    gene <- names(plots)[i]; s <- effective[[gene]]
    files[i] <- file.path("gene_boxplots", paste0(sprintf("%03d_", i),
      omix_safe_filename(gene), ".", s$image_format))
    device <- switch(s$image_format, pdf = grDevices::cairo_pdf,
                     svg = grDevices::svg, png = "png", tiff = "tiff")
    ggplot2::ggsave(file.path(output_dir, files[i]), plots[[i]], device = device,
      width = s$image_width, height = s$image_height, units = "in", dpi = s$image_dpi)
  }
  context_hash <- unname(tools::md5sum(context_file))
  settings_hash <- unname(tools::md5sum(settings_file))
  manifest <- list(schema_version = 1L, renderer_version = 1L, module_version = "2.1.0",
    bundle_id = paste(context_hash, settings_hash, sep = ":"), parent_bundle_id = parent,
    context_md5 = context_hash, settings_md5 = settings_hash,
    created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    renderer_md5 = .omix_figure_source_hashes,
    R_version = R.version.string, ggplot2_version = as.character(utils::packageVersion("ggplot2")),
    jitter_seed = 1L, genes = names(effective), figures = files)
  jsonlite::write_json(manifest, file.path(bundle, "manifest.json"), auto_unbox = TRUE,
                       pretty = TRUE, null = "null")
  invisible(list(plots = plots, settings = effective, bundle = bundle, manifest = manifest))
}

omix_finish_figures <- function(result, output_dir, settings, width, height, dpi,
                                analysis_settings) {
  context <- result$render_context
  if (is.null(context) && !is.null(result$legacy_result)) context <- result$legacy_result$render_context
  effective <- setNames(lapply(names(result$plots), function(gene)
    omix_figure_defaults(context, width, height, dpi)), names(result$plots))
  effective <- omix_figure_apply_patch(effective, omix_read_figure_settings(settings))
  summary <- utils::read.csv(result$output_files$summary, check.names = FALSE)
  for (name in setdiff(names(analysis_settings), names(summary)))
    summary[[name]] <- analysis_settings[[name]]
  version <- omix_write_figure_version(context, result$statistics, effective, output_dir,
                                       analysis_summary = summary)
  result$plots <- version$plots; result$figure_settings <- version$settings
  result$output_files$figure_bundle <- version$bundle
  result
}

omix_render_gene_boxplots <- function(bundle_dir, output_dir, settings = NULL) {
  omix_figure_json()
  if (missing(output_dir) || !is.character(output_dir) || length(output_dir) != 1L || !nzchar(output_dir))
    stop("Supply a new output directory")
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE)))
    stop("Choose a new, empty output directory for each figure version")
  manifest <- jsonlite::read_json(file.path(bundle_dir, "manifest.json"), simplifyVector = TRUE)
  if (!identical(as.numeric(manifest$schema_version), 1) ||
      !identical(as.numeric(manifest$renderer_version), 1)) stop("Unsupported figure bundle version")
  if (!identical(manifest$renderer_md5, .omix_figure_source_hashes))
    stop("Renderer source differs from the bundle; use the recorded module revision")
  if (!identical(manifest$ggplot2_version, as.character(utils::packageVersion("ggplot2"))))
    stop("ggplot2 version differs from the bundle; use the recorded runtime")
  if (!identical(manifest$R_version, R.version.string))
    stop("R version differs from the bundle; use the recorded runtime")
  context_path <- file.path(bundle_dir, "context.json")
  settings_path <- file.path(bundle_dir, "settings.json")
  if (!identical(unname(tools::md5sum(context_path)), manifest$context_md5) ||
      !identical(unname(tools::md5sum(settings_path)), manifest$settings_md5)) stop("Figure bundle checksum mismatch")
  saved <- jsonlite::unserializeJSON(paste(readLines(context_path, warn = FALSE), collapse = "\n"))
  if (!omix_figure_plain(saved) || !is.list(saved$renderer_args) ||
      !is.data.frame(saved$renderer_args$df_long) ||
      !setequal(names(saved$renderer_args), names(formals(gene_boxplot_core)))) stop("Invalid figure context")
  original <- jsonlite::read_json(settings_path, simplifyVector = FALSE)
  original <- omix_read_figure_settings(original)
  effective <- omix_figure_apply_patch(original$genes, omix_read_figure_settings(settings))
  boxplot_load_packages()
  omix_write_figure_version(saved$renderer_args, saved$analysis_statistics, effective,
    output_dir, parent = manifest$bundle_id, context_source = context_path)
}
