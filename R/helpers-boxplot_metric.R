#' Get the colors of the metric boxplots
#'
#' @return named list with \code{boxplot_fill}, \code{hline_color}, \code{jitter_points_color}
#'   and \code{edge_color} from \code{settings.json}
#'
#' @keywords internal
.get_boxplot_settings <- function() {
  list(
    boxplot_fill = .get_setting("BOXPLOT_FILL"),
    hline_color = .get_setting("HLINE_COLOR"),
    jitter_points_color = .get_setting("JITTER_POINST_COLOR"),
    edge_color = .get_setting("EDGE_COLOR")
  )
}

#' Filter the rows of a metric boxplot by normalization type and fit source
#'
#' @param dt data.table with metrics or scores
#' @param normalization_type string with the resolved normalization type
#' @param fit_source string with the fit source, or \code{NULL}
#'
#' @return \code{data.table} with the selected rows; warns when \code{fit_source} has no rows
#'
#' @examples
#' \donttest{
#' dt <- data.table::data.table(normalization_type = c("GR", "GR", "RV"),
#'                              fit_source = c("gDR", "alt", "gDR"),
#'                              xc50 = c(0.1, 0.2, 0.3))
#' gDRplots:::.filter_boxplot_data(dt, normalization_type = "GR", fit_source = "gDR")
#' }
#'
#' @keywords internal
.filter_boxplot_data <- function(dt,
                                 normalization_type,
                                 fit_source) {
  checkmate::assert_data_table(dt)
  checkmate::assert_string(normalization_type)
  checkmate::assert_string(fit_source, null.ok = TRUE)

  filter_expr <- substitute(normalization_type == norm_type & fit_source == fit_src,
                            list(norm_type = normalization_type, fit_src = fit_source))
  .warn_no_fit_source(dt, normalization_type, fit_source)
  dt[eval(filter_expr)]
}

#' Get the fill color of plain boxplots
#'
#' @param colors_vec character vector of colors, or \code{NULL}
#' @param boxplot_fill string with the default fill color
#'
#' @return the first color of \code{colors_vec} if all its colors are valid,
#'    else \code{boxplot_fill}
#'
#' @examples
#' \donttest{
#' gDRplots:::.get_boxplot_fill_color(colors_vec = NULL, boxplot_fill = "#A6CEE3")
#' gDRplots:::.get_boxplot_fill_color(colors_vec = c("red", "blue"), boxplot_fill = "#A6CEE3")
#' }
#'
#' @keywords internal
.get_boxplot_fill_color <- function(colors_vec,
                                    boxplot_fill) {
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_string(boxplot_fill)

  if (is.null(colors_vec) || !all(vapply(colors_vec, is_valid_color, logical(1)))) {
    boxplot_fill
  } else {
    colors_vec[1]
  }
}

#' Get the fill colors of boxplots colored by a category
#'
#' @param dt data.table with the rows to plot
#' @param col_var string name of the category column
#' @param colors_vec character vector of colors, or \code{NULL}
#'
#' @return character vector of colors named by the values of \code{col_var},
#'   in the order of the rows
#'
#' @examples
#' \donttest{
#' dt <- data.table::data.table(Tissue = c("tissue_y", "tissue_x", "tissue_y"))
#' gDRplots:::.get_boxplot_category_colors(dt, col_var = "Tissue", colors_vec = NULL)
#' gDRplots:::.get_boxplot_category_colors(dt, col_var = "Tissue", colors_vec = c("red", "blue"))
#' }
#'
#' @keywords internal
.get_boxplot_category_colors <- function(dt,
                                         col_var,
                                         colors_vec) {
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(col_var, choices = names(dt))
  checkmate::assert_character(colors_vec, null.ok = TRUE)

  n_categories <- NROW(unique(dt[[col_var]]))
  fill_colors <-
    if (is.null(colors_vec) || !all(vapply(colors_vec, is_valid_color, logical(1)))) {
    get_qual_colors(n_categories)
  } else if (NROW(colors_vec) != n_categories) {
    grDevices::colorRampPalette(colors_vec)(n_categories)
  } else {
    colors_vec
  }
  names(fill_colors) <- unique(dt[[col_var]])
  fill_colors
}

#' Plot plain boxplots of a metric
#'
#' @param dt data.table with the rows to plot
#' @param group_var string name of the column on the x axis
#' @param metric string name of the metric column
#' @param fill_color string with the fill color
#' @param settings list from \code{.get_boxplot_settings()}
#'
#' @return \code{ggplot} object with the zero line and the boxplots
#'
#' @examples
#' \donttest{
#' dt <- data.table::data.table(Tissue = c("tissue_x", "tissue_x", "tissue_y", "tissue_y"),
#'                              xc50 = c(0.1, 0.2, 0.3, 0.4))
#' gDRplots:::.plot_boxplot_plain(dt,
#'                                group_var = "Tissue",
#'                                metric = "xc50",
#'                                fill_color = "#A6CEE3",
#'                                settings = gDRplots:::.get_boxplot_settings())
#' }
#'
#' @keywords internal
.plot_boxplot_plain <- function(dt,
                                group_var,
                                metric,
                                fill_color,
                                settings) {
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(group_var, choices = names(dt))
  checkmate::assert_choice(metric, choices = names(dt))
  checkmate::assert_string(fill_color)
  checkmate::assert_list(settings, types = "character")

  ggplot2::ggplot(data = dt,
                  mapping = ggplot2::aes(x = get(group_var), y = get(metric))) +
    ggplot2::geom_hline(yintercept = 0,
                        color = settings$hline_color, linetype = "solid") +
    ggplot2::geom_boxplot(fill = fill_color,
                          color = settings$edge_color,
                          alpha = 0.25, staplewidth = 0.5,
                          na.rm = TRUE, outliers = FALSE)
}

#' Plot boxplots of a metric colored by a category, with its legend
#'
#' @inheritParams .plot_boxplot_plain
#' @param col_var string name of the category column
#' @param fill_colors character vector from \code{.get_boxplot_category_colors()}
#'
#' @return \code{ggplot} object with the zero line, the legend points and the boxplots
#'
#' @examples
#' \donttest{
#' dt <- data.table::data.table(CellLineName = c("cellline_A", "cellline_A",
#'                                               "cellline_B", "cellline_B"),
#'                              Tissue = c("tissue_x", "tissue_x", "tissue_y", "tissue_y"),
#'                              xc50 = c(0.1, 0.2, 0.3, 0.4))
#' fill_colors <- gDRplots:::.get_boxplot_category_colors(dt, col_var = "Tissue", colors_vec = NULL)
#' gDRplots:::.plot_boxplot_by_category(dt,
#'                                      group_var = "CellLineName",
#'                                      metric = "xc50",
#'                                      col_var = "Tissue",
#'                                      fill_colors = fill_colors,
#'                                      settings = gDRplots:::.get_boxplot_settings())
#' }
#'
#' @keywords internal
.plot_boxplot_by_category <- function(dt,
                                      group_var,
                                      metric,
                                      col_var,
                                      fill_colors,
                                      settings) {
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(group_var, choices = names(dt))
  checkmate::assert_choice(metric, choices = names(dt))
  checkmate::assert_choice(col_var, choices = names(dt))
  checkmate::assert_character(fill_colors)
  checkmate::assert_list(settings, types = "character")

  ggplot2::ggplot(data = dt,
                  mapping = ggplot2::aes(x = get(group_var), y = get(metric))) +
    ggplot2::geom_hline(yintercept = 0,
                        color = settings$hline_color, linetype = "solid") +
    ggplot2::geom_point(ggplot2::aes(fill = get(col_var)),
                        size = -1, alpha = 0.25, na.rm = TRUE) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = get(col_var)),
                          color = settings$edge_color,
                          alpha = 0.25, staplewidth = 0.5,
                          na.rm = TRUE, outliers = FALSE,
                          show.legend = FALSE) +
    ggplot2::scale_fill_manual(name = col_var,
                               values = fill_colors) +
    ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(shape = 22, size = 10)))
}

#' Plot boxplots of a metric colored by group, without legend
#'
#' @inheritParams .plot_boxplot_plain
#' @param fill_colors character vector of colors named by group
#'
#' @return \code{ggplot} object with the zero line and the boxplots
#'
#' @examples
#' \donttest{
#' dt <- data.table::data.table(Tissue = c("tissue_x", "tissue_x", "tissue_y", "tissue_y"),
#'                              xc50 = c(0.1, 0.2, 0.3, 0.4))
#' gDRplots:::.plot_boxplot_by_group(dt,
#'                                   group_var = "Tissue",
#'                                   metric = "xc50",
#'                                   fill_colors = c(tissue_x = "red", tissue_y = "blue"),
#'                                   settings = gDRplots:::.get_boxplot_settings())
#' }
#'
#' @keywords internal
.plot_boxplot_by_group <- function(dt,
                                   group_var,
                                   metric,
                                   fill_colors,
                                   settings) {
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(group_var, choices = names(dt))
  checkmate::assert_choice(metric, choices = names(dt))
  checkmate::assert_character(fill_colors)
  checkmate::assert_list(settings, types = "character")

  ggplot2::ggplot(data = dt,
                  mapping = ggplot2::aes(x = get(group_var),
                                         y = get(metric))) +
    ggplot2::geom_hline(yintercept = 0,
                        color = settings$hline_color, linetype = "solid") +
    ggplot2::geom_boxplot(ggplot2::aes(fill = get(group_var)),
                          color = settings$edge_color, alpha = 0.25, staplewidth = 0.5,
                          na.rm = TRUE, outliers = FALSE, show.legend = FALSE) +
    ggplot2::scale_fill_manual(name = group_var, values = fill_colors) +
    ggplot2::guides(fill = "none")
}

#' Add the jitter points of the metric boxplots
#'
#' Points are colored by \code{point_var} when \code{colored_pts_flag} is \code{TRUE}
#' and \code{point_var} has fewer than 10 values.
#'
#' @param plt \code{ggplot} object
#' @param dt data.table with the rows to plot
#' @param point_var string name of the column of the points
#' @param colored_pts_flag logical flag to color the points
#' @param settings list from \code{.get_boxplot_settings()}
#'
#' @return \code{ggplot} object with the jitter points
#'
#' @keywords internal
.add_boxplot_points <- function(plt,
                                dt,
                                point_var,
                                colored_pts_flag,
                                settings) {
  checkmate::assert_class(plt, "ggplot")
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(point_var, choices = names(dt))
  checkmate::assert_flag(colored_pts_flag)
  checkmate::assert_list(settings, types = "character")

  if (colored_pts_flag && NROW(unique(dt[[point_var]])) >= 10) {
    colored_pts_flag <- FALSE
  }

  if (colored_pts_flag) {
    color_points <- get_qual_colors(NROW(unique(dt[[point_var]])))
    names(color_points) <- unique(dt[[point_var]])

    plt +
      ggplot2::geom_jitter(mapping = ggplot2::aes(color = get(point_var)),
                           size = 2, alpha = 0.75,
                           width = 0.2, height = 0, na.rm = TRUE) +
      ggplot2::scale_color_manual(name = gDRutils::get_env_identifiers("drug_name"),
                                  values = color_points) +
      ggplot2::guides(color = ggplot2::guide_legend(title = point_var))
  } else {
    plt +
      ggplot2::geom_jitter(color = settings$jitter_points_color, alpha = 0.75,
                           width = 0.2, height = 0, na.rm = TRUE)
  }
}

#' Resolve the groups of a metric boxplot by group
#'
#' @param dt data.table with the rows of the selection
#' @param group_var string name of the group column
#' @param group_names character vector with the requested groups, or \code{NULL} for all
#'
#' @return list with \code{dt} (rows of the groups), \code{group_names} (sorted groups in the rows)
#'   and \code{group_names_requested}; warns when every group has one row or there is one group
#'
#' @examples
#' \donttest{
#' dt <- data.table::data.table(Tissue = c("tissue_y", "tissue_x", "tissue_y", "tissue_x", "tissue_z"),
#'                              xc50 = c(0.1, 0.2, 0.3, 0.4, 0.5))
#' gDRplots:::.resolve_boxplot_groups(dt,
#'                                    group_var = "Tissue",
#'                                    group_names = c("tissue_y", "tissue_x"))
#' }
#'
#' @keywords internal
.resolve_boxplot_groups <- function(dt,
                                    group_var,
                                    group_names) {
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(group_var, choices = names(dt))
  checkmate::assert_character(group_names, null.ok = TRUE)

  group_names_requested <- unique(group_names)
  group_names <- if (is.null(group_names)) {
    sort(unique(dt[[group_var]]))
  } else {
    sort(intersect(unique(dt[[group_var]]), group_names))
  }
  dt <- dt[get(group_var) %in% group_names, ]

  if (data.table::uniqueN(dt[[group_var]]) >= NROW(dt)) {
    warning("Every group has only one value. Boxplots cannot be drawn properly, but individual points will be plotted.")
  }
  if (NROW(unique(dt[[group_var]])) == 1) {
    warning("The `group_var` sholud have more unique values than 1 to create boxplots.")
  }

  list(dt = dt, group_names = group_names, group_names_requested = group_names_requested)
}

#' Get the caption of a metric boxplot by group without values to draw
#'
#' @param values numeric vector with the values of the metric
#'
#' @return string when all values are NA or all are infinite, else \code{NULL}
#'
#' @examples
#' \donttest{
#' gDRplots:::.get_boxplot_caption(c(NA_real_, NA_real_))
#' gDRplots:::.get_boxplot_caption(c(Inf, -Inf))
#' gDRplots:::.get_boxplot_caption(c(0.1, NA))
#' }
#'
#' @keywords internal
.get_boxplot_caption <- function(values) {
  checkmate::assert_numeric(values)

  if (all(is.na(values))) {
    "All values for selected metric are NAs."
  } else if (all(is.infinite(values))) {
    "All values for selected metric are infinite."
  } else {
    NULL
  }
}

#' Mark the points to label in a metric boxplot by group
#'
#' Only rows with a value of \code{metric} can be labeled.
#'
#' @param dt data.table with the rows to plot
#' @param metric string name of the metric column
#' @param point_var string name of the column used as label
#' @param named_n number of points to label
#' @param named_n_mode string, \code{"top"} or \code{"bottom"}
#'
#' @return list with \code{dt} (a copy with columns \code{is_labeled} and \code{label})
#'   and \code{named_n} (capped at the number of rows with a value)
#'
#' @examples
#' \donttest{
#' dt <- data.table::data.table(CellLineName = c("cellline_A", "cellline_B", "cellline_C"),
#'                              xc50 = c(0.3, 0.1, 0.2))
#' gDRplots:::.set_boxplot_rank_labels(dt,
#'                                     metric = "xc50",
#'                                     point_var = "CellLineName",
#'                                     named_n = 2,
#'                                     named_n_mode = "bottom")
#' }
#'
#' @keywords internal
.set_boxplot_rank_labels <- function(dt,
                                     metric,
                                     point_var,
                                     named_n,
                                     named_n_mode) {
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(metric, choices = names(dt))
  checkmate::assert_choice(point_var, choices = names(dt))
  checkmate::assert_number(named_n, lower = 0)
  checkmate::assert_choice(named_n_mode, choices = c("top", "bottom"))

  dt <- data.table::copy(dt)
  data.table::setorderv(dt, cols = metric)
  dt[, `:=`(is_labeled = FALSE, label = "")]
  if (named_n > 0) {
    named_n <- min(named_n, NROW(dt[!is.na(get(metric)), ]))
    if (named_n_mode == "top") {
      dt <- dt[order(-get(metric)), ][seq_len(named_n), `:=`(is_labeled = TRUE, label = get(point_var))]
    } else if (named_n_mode == "bottom") {
      dt <- dt[order(get(metric)), ][seq_len(named_n), `:=`(is_labeled = TRUE, label = get(point_var))]
    }
  }
  list(dt = dt, named_n = named_n)
}

#' Add the labels and the rank-colored points of a metric boxplot by group
#'
#' @param plt \code{ggplot} object
#' @param dt_lbl data.table with the labeled rows that have a value
#' @param group_var string name of the group column
#' @param metric string name of the metric column
#' @param named_n number of labeled points; no labels for 0
#' @param settings list from \code{.get_boxplot_settings()}
#'
#' @return \code{ggplot} object with the labels and the points
#'
#' @keywords internal
.add_boxplot_rank_layers <- function(plt,
                                     dt_lbl,
                                     group_var,
                                     metric,
                                     named_n,
                                     settings) {
  checkmate::assert_class(plt, "ggplot")
  checkmate::assert_data_table(dt_lbl)
  checkmate::assert_choice(group_var, choices = names(dt_lbl))
  checkmate::assert_choice(metric, choices = names(dt_lbl))
  checkmate::assert_number(named_n, lower = 0)
  checkmate::assert_list(settings, types = "character")

  if (named_n > 0) {
    plt <- plt +
      ggrepel::geom_text_repel(data = dt_lbl,
                               mapping = ggplot2::aes(x = get(group_var),
                                                      y = get(metric),
                                                      label = label),
                               size = 3, max.overlaps = 20, show.legend = FALSE)
  }
  plt +
    ggplot2::geom_jitter(mapping = ggplot2::aes(color = is_labeled),
                         size = 2, alpha = 0.75,
                         width = 0.2, height = 0, na.rm = TRUE,
                         show.legend = FALSE) +
    ggplot2::scale_color_manual(values = c("TRUE" = "red",
                                           "FALSE" = settings$jitter_points_color))
}

#' Add the theme of the metric boxplots
#'
#' @param plt \code{ggplot} object
#'
#' @return \code{ggplot} object with \code{ggplot2::theme_bw()} and small axis texts
#'
#' @keywords internal
.add_boxplot_theme <- function(plt) {
  checkmate::assert_class(plt, "ggplot")

  plt +
    .theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 8, angle = 90, vjust = 1, hjust = 1),
                   axis.text.y = ggplot2::element_text(size = 8),
                   plot.title = ggplot2::element_text(size = 10),
                   panel.grid.minor = ggplot2::element_blank())
}

#' Plot boxplots of a metric by group for one selection
#'
#' Prepares the rows of one selection and draws its boxplots with labeled points.
#'
#' @param dt data.table with the rows of the selection and the columns \code{group_var},
#'   \code{point_var} and \code{metric}
#' @param group_var string name of the group column
#' @param group_names character vector with the requested groups, or \code{NULL} for all
#' @param metric string name of the metric column; \code{"xc50"} is shown in log10
#' @param point_var string name of the column used as label
#' @param named_n number of points to label
#' @param named_n_mode string, \code{"top"} or \code{"bottom"}
#' @param grouped_flag logical flag to color the boxes by group
#' @param colors_vec character vector of colors, or \code{NULL}
#' @param normalization_type string with the resolved normalization type
#' @param selection_label string with the selection shown in the title
#' @param with_inf logical flag to keep infinite values; \code{FALSE} sets them to \code{NA}
#'
#' @return \code{ggplot} object with the boxplots, the labels and the points
#'
#' @examples
#' \donttest{
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("sa")]]
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#' dt <- dt_metrics[normalization_type == "GR" & DrugName == "drug_001",
#'                  c("Tissue", "CellLineName", "xc50"), with = FALSE]
#'
#' gDRplots:::.plot_boxplot_metric_by_grp(dt,
#'                                        group_var = "Tissue",
#'                                        group_names = NULL,
#'                                        metric = "xc50",
#'                                        point_var = "CellLineName",
#'                                        named_n = 3,
#'                                        named_n_mode = "bottom",
#'                                        grouped_flag = FALSE,
#'                                        colors_vec = NULL,
#'                                        normalization_type = "GR",
#'                                        selection_label = "drug_001")
#' }
#'
#' @keywords internal
.plot_boxplot_metric_by_grp <- function(dt,
                                        group_var,
                                        group_names,
                                        metric,
                                        point_var,
                                        named_n,
                                        named_n_mode,
                                        grouped_flag,
                                        colors_vec,
                                        normalization_type,
                                        selection_label,
                                        with_inf = TRUE) {
  checkmate::assert_data_table(dt)
  checkmate::assert_choice(group_var, choices = names(dt))
  checkmate::assert_character(group_names, null.ok = TRUE)
  checkmate::assert_choice(metric, choices = names(dt))
  checkmate::assert_choice(point_var, choices = names(dt))
  checkmate::assert_number(named_n, lower = 0)
  checkmate::assert_choice(named_n_mode, choices = c("top", "bottom"))
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_string(normalization_type)
  checkmate::assert_string(selection_label)
  checkmate::assert_flag(with_inf)

  settings <- .get_boxplot_settings()

  groups <- .resolve_boxplot_groups(dt, group_var, group_names)
  dt <- groups$dt
  group_names <- groups$group_names

  # log10 for xc50
  if (metric == "xc50") {
    dt[, (metric) := log10(get(metric))]
  }

  caption_info <- .get_boxplot_caption(dt[[metric]])

  # NA is not shown on the boxplots
  if (!with_inf) {
    dt[is.infinite(get(metric)), (metric) := NA]
  }

  ranked <- .set_boxplot_rank_labels(dt, metric, point_var, named_n, named_n_mode)
  dt <- ranked$dt

  plt_title <- sprintf("%s for %s by %s",
                       gDRplots::get_hm_title(metric, normalization_type),
                       selection_label,
                       group_var)

  dt_lbl <- data.table::copy(dt)[!is.na(get(metric)), ]
  data.table::setorderv(dt, group_var)
  dt[[group_var]] <- factor(dt[[group_var]], levels = group_names)

  if (grouped_flag) {
    fill_colors <- .resolve_group_colors(group_names_requested = groups$group_names_requested,
                                         group_names = group_names,
                                         colors_vec = colors_vec)
    plt <- .plot_boxplot_by_group(dt, group_var, metric, fill_colors, settings)
  } else {
    fill_color <- .get_boxplot_fill_color(colors_vec, settings$boxplot_fill)
    plt <- .plot_boxplot_plain(dt, group_var, metric, fill_color, settings)
  }

  plt <- .add_boxplot_rank_layers(plt, dt_lbl, group_var, metric, ranked$named_n, settings)

  plt <- plt +
    ggplot2::labs(title = plt_title,
                  y = get_hm_title(metric, normalization_type),
                  x = "",
                  caption = caption_info)
  plt <- .add_boxplot_theme(plt)

  return(plt)
}
