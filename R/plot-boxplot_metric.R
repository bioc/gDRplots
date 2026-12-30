#' Plot box plots for metric for single-agent data grouped by selected variable
#'
#' @param dt_metrics data.table representing data from the \code{Metrics} assay,
#'    outputted by \code{gDRutils::convert_se_assay_to_dt(se, "Metrics")}
#'    and single-agent \code{SummarizedExperiment}
#' @param group_var string name of group variable; one of: \code{"CellLineName"} or \code{"DrugName"}
#' @param normalization_type string with the normalization type to plot, or \code{NULL} (default) for
#'   the first one of the experiment type: the first value its fit profile slices by, which is "GR"
#'   for the built-in types. A type that the experiment type does not declare is an
#'   error; a declared one that is not in the rows gives a warning.
#' @param metric string name of the metric;
#'    one of: "xc50" ("GR50" or "IC50" - respectively depending on \code{normalization_type}),
#'    "x_max" ("GR Max" or "E Max") or "x_mean" ("GR Mean" or "RV Mean"),
#'    but the values from any numeric column can be displayed
#' @param fit_source string source name for metrics
#' @param grouped_flag a logical flag whether the boxplots should be grouped and
#'    colored by \code{Tissue} for \code{group_var} set as \code{"CellLineName"}
#'    and \code{drug_moa} - for \code{"DrugName"}
#' @param colored_pts_flag a logical flag whether the points should be colored by grouped variable -
#'    for \code{group_var} equal \code{"CellLineName"} points will be colored by \code{"DrugName"}
#'    and similarly vice versa
#' @param colors_vec character vector with colors (name or hex value) to color boxplots;
#'    for \code{grouped_flag} set as \code{FALSE} only first from vector will be used
#' @param with_inf a logical flag indicating whether infinite values should be shown on boxplots
#' @param experiment_type string with the name or the key of an experiment type registered in gDRutils,
#'   or \code{NULL} (default) for the single-agent type. It gives the default and the allowed values
#'   of \code{normalization_type}, and the label of \code{metric} on the y axis when its record
#'   declares one (the \code{metrics} field of
#'   \code{\link[gDRutils:get_experiment_type]{gDRutils::get_experiment_type}}). With \code{NULL}
#'   the y axis keeps the label the plots had before the types were registered
#'
#' @return \code{ggplot} object containing boxplots for selected single-agent metric
#'    grouped by \code{group_var}
#'
#' @keywords single-agent_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("sa")]]
#'
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#'
#' plot_boxplot_metric_sa(dt_metrics,
#'                        group_var = "CellLineName")
#'
#' plot_boxplot_metric_sa(dt_metrics,
#'                        group_var = "DrugName")
#'
#' plot_boxplot_metric_sa(dt_metrics,
#'                        group_var = "DrugName",
#'                        metric = "x_AOC_range",
#'                        colors_vec = "grey",
#'                        colored_pts_flag = TRUE)
#'
#' plot_boxplot_metric_sa(dt_metrics,
#'                        group_var = "CellLineName",
#'                        normalization_type = "RV",
#'                        metric = "x_max",
#'                        colors_vec = c("gold", "darkorange", "darkcyan", "darkblue"),
#'                        grouped_flag = TRUE)
#'
#' @export
plot_boxplot_metric_sa <- function(
    dt_metrics,
    group_var,
    normalization_type = NULL,
    metric = "xc50",
    fit_source = "gDR",
    grouped_flag = FALSE,
    colored_pts_flag = FALSE,
    colors_vec = NULL,
    with_inf = FALSE,
    experiment_type = NULL
) {

  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  tissue <- gDRutils::get_env_identifiers("cellline_tissue")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  drug_MOA <- gDRutils::get_env_identifiers("drug_moa")

  checkmate::assert_data_table(dt_metrics)
  checkmate::assert_choice(group_var, choices = c(cellline_name, drug_name))

  # check input data
  if (group_var == cellline_name) {
    point_var <- drug_name
    col_var <- tissue
  } else if (group_var == drug_name) {
    point_var <- cellline_name
    col_var <- drug_MOA
  }

  normalization_type <- .resolve_normalization_type(normalization_type, dt_metrics, experiment_type)
  numeric_columns <- names(dt_metrics)[vapply(dt_metrics, is.numeric, logical(1))]
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_metrics),
                          must.include = c(cellline_name, drug_name, col_var, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_flag(colored_pts_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_flag(with_inf)
  checkmate::assert_string(experiment_type, null.ok = TRUE)
  settings <- .get_boxplot_settings()

  if (grouped_flag && colored_pts_flag) {
    message("Please, choose only one coloring option: either `grouped_flag` or `colored_pts_flag`.")
  }

  dt_met <- .filter_boxplot_data(dt_metrics, normalization_type, fit_source)
  dt_met <- dt_met[, c(group_var, point_var, col_var, metric), with = FALSE]

  if (metric == "xc50") {
    dt_met[, (metric) := log10(get(metric))]
  }

  # handle -Inf (NA will be not shown on boxplots when with_inf = FALSE)
  if (!with_inf) {
    dt_met[is.infinite(get(metric)), (metric) := NA]
  }

  group_label <- if (point_var == cellline_name) {
    "celllines"
  } else {
    "drugs"
  }
  plt_title <- sprintf("Number of unique %s: %s", group_label, NROW(unique(dt_met[[point_var]])))

  if (grouped_flag) {
    data.table::setorderv(dt_met, col_var)
    dt_met[[group_var]] <- factor(dt_met[[group_var]], levels = unique(dt_met[[group_var]]))

    fill_colors <- .get_boxplot_category_colors(dt_met, col_var, colors_vec)
    plt <- .plot_boxplot_by_category(dt_met, group_var, metric, col_var, fill_colors, settings,
                                     na_rm_points = TRUE)
  } else {
    data.table::setorderv(dt_met, group_var)
    dt_met[[group_var]] <- factor(dt_met[[group_var]])

    fill_color <- .get_boxplot_fill_color(colors_vec, settings$boxplot_fill)
    plt <- .plot_boxplot_plain(dt_met, group_var, metric, fill_color, settings, na_rm = TRUE) +
      ggplot2::theme(legend.position = "none")
  }

  plt <- .add_boxplot_points(plt, dt_met, point_var, colored_pts_flag, settings)

  plt <- plt +
    ggplot2::labs(title = plt_title,
                  y = .get_metric_label(metric, normalization_type, experiment_type),
                  x = "")
  plt <- .add_boxplot_theme(plt)

  return(plt)
}

#' Plot box plots for metric for single-agent data grouped by cell line names
#'
#' @inheritParams plot_boxplot_metric_sa
#'
#' @return \code{ggplot} object containing boxplots for selected single-agent metric
#'    grouped by cellline names
#'
#' @keywords single-agent_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("sa")]]
#'
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#'
#' plot_boxplot_metric_sa_by_CLs(dt_metrics)
#'
#' plot_boxplot_metric_sa_by_CLs(dt_metrics,
#'                               grouped_flag = TRUE)
#'
#' plot_boxplot_metric_sa_by_CLs(dt_metrics,
#'                               with_inf = TRUE)
#'
#' plot_boxplot_metric_sa_by_CLs(dt_metrics,
#'                               metric = "x_AOC",
#'                               colors_vec = "gold")
#'
#' plot_boxplot_metric_sa_by_CLs(
#'   dt_metrics,
#'   metric = "x_max",
#'   colored_pts_flag = TRUE)
#'
#' plot_boxplot_metric_sa_by_CLs(
#'   dt_metrics,
#'   metric = "x_mean",
#'   grouped_flag = TRUE,
#'   colors_vec = c("deeppink", "darkcyan", "orange", "darkblue"))
#'
#' @export
plot_boxplot_metric_sa_by_CLs <- function(
    dt_metrics,
    normalization_type = NULL,
    metric = "xc50",
    fit_source = "gDR",
    grouped_flag = FALSE,
    colored_pts_flag = FALSE,
    colors_vec = NULL,
    with_inf = FALSE,
    experiment_type = NULL
) {

  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  tissue <- gDRutils::get_env_identifiers("cellline_tissue")
  drug_name <- gDRutils::get_env_identifiers("drug_name")

  checkmate::assert_data_table(dt_metrics)
  normalization_type <- .resolve_normalization_type(normalization_type, dt_metrics, experiment_type)
  numeric_columns <- names(dt_metrics)[vapply(dt_metrics, is.numeric, logical(1))]
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_metrics),
                          must.include = c(cellline_name, tissue, drug_name, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_flag(colored_pts_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_flag(with_inf)
  checkmate::assert_string(experiment_type, null.ok = TRUE)

  plt <-
    plot_boxplot_metric_sa(
      dt_metrics = dt_metrics,
      group_var = cellline_name,
      normalization_type = normalization_type,
      metric = metric,
      fit_source = fit_source,
      grouped_flag = grouped_flag,
      colored_pts_flag = colored_pts_flag,
      colors_vec = colors_vec,
      with_inf = with_inf,
      experiment_type = experiment_type
    )

  return(plt)
}

#' Plot box plots for metric for single-agent data grouped by drug names
#'
#' @inheritParams plot_boxplot_metric_sa
#'
#' @return \code{ggplot} object containing boxplots for selected single-agent metric
#'    grouped by drug names
#'
#' @keywords single-agent_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("sa")]]
#'
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#'
#' plot_boxplot_metric_sa_by_drugs(dt_metrics,
#'                                 normalization_type = "RV")
#'
#' plot_boxplot_metric_sa_by_drugs(dt_metrics,
#'                                 normalization_type = "RV",
#'                                 grouped_flag = TRUE)
#'
#' plot_boxplot_metric_sa_by_drugs(dt_metrics,
#'                                 metric = "x_AOC",
#'                                 colors_vec = "gold")
#'
#' plot_boxplot_metric_sa_by_drugs(
#'   dt_metrics,
#'   metric = "x_max",
#'   colored_pts_flag = TRUE)
#'
#' plot_boxplot_metric_sa_by_drugs(
#'   dt_metrics,
#'   metric = "x_mean",
#'   grouped_flag = TRUE,
#'   colors_vec = c("deeppink", "darkcyan", "orange", "darkblue", "limegreen"))
#'
#' @export
plot_boxplot_metric_sa_by_drugs <- function(
    dt_metrics,
    normalization_type = NULL,
    metric = "xc50",
    fit_source = "gDR",
    grouped_flag = FALSE,
    colored_pts_flag = FALSE,
    colors_vec = NULL,
    with_inf = FALSE,
    experiment_type = NULL
) {

  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  drug_MOA <- gDRutils::get_env_identifiers("drug_moa")

  checkmate::assert_data_table(dt_metrics)
  normalization_type <- .resolve_normalization_type(normalization_type, dt_metrics, experiment_type)
  numeric_columns <- names(dt_metrics)[vapply(dt_metrics, is.numeric, logical(1))]
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_metrics),
                          must.include = c(cellline_name, drug_name, drug_MOA, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_flag(colored_pts_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_flag(with_inf)
  checkmate::assert_string(experiment_type, null.ok = TRUE)

  plt <-
    plot_boxplot_metric_sa(
      dt_metrics = dt_metrics,
      group_var = drug_name,
      normalization_type = normalization_type,
      metric = metric,
      fit_source = fit_source,
      grouped_flag = grouped_flag,
      colored_pts_flag = colored_pts_flag,
      colors_vec = colors_vec,
      with_inf = with_inf,
      experiment_type = experiment_type
    )

  return(plt)
}

#' Plot box plots for metric for single-agent data grouped by selected variable
#'
#' @inheritParams plot_boxplot_metric_sa
#'
#' @param selection_var string name of selected main variable - one value from column
#'    \code{"CellLineName"} or \code{"DrugName"}
#' @param selection_name string name of selected variable value from column \code{selection_var}
#'    to filter data for plotting
#' @param group_var string name of group variable; should to be not numeric variable from \code{dt_metrics}
#'    different than \code{selection_var} and not containing unique values for each row
#' @param group_names character vector with names to subset from column \code{group_var};
#'    if \code{NULL} then all values will be plotted
#' @param named_n number of points to label based on the highest or lowest \code{metric} values;
#'    if \code{group_var} is \code{"DrugName"}, points are labeled by \code{"CellLineName"}
#'    and similarly vice versa
#' @param named_n_mode string determines whether the labels are applied to the highest or lowest
#'    values of \code{metric}; one of: \code{"top"} or \code{"bottom"}
#' @param grouped_flag logical flag whether the boxplots should be colored by \code{group_var}
#' @param colors_vec character vector of colors (name or hex value), matched to
#'    \code{group_names} by position (1st color = 1st name) when \code{grouped_flag = TRUE},
#'    independent of final plot order; missing/invalid/extra entries fall back to the default
#'    palette per group. If \code{grouped_flag = FALSE}, only the first color is used.
#'
#' @return \code{ggplot} object containing boxplots for selected single-agent metric
#'    grouped by selected variable
#'
#' @keywords single-agent_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("sa")]]
#'
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#' invisible(dt_metrics[, Tissue_grp := data.table::fifelse(Tissue == "tissue_w",
#'                                                          "tissue_w",
#'                                                          "tissue_other")])
#'
#' plot_boxplot_metric_sa_by_grp(dt_metrics,
#'                               selection_var = "DrugName",
#'                               selection_name = "drug_011",
#'                               group_var = "Tissue")
#'
#' plot_boxplot_metric_sa_by_grp(dt_metrics,
#'                               selection_var = "DrugName",
#'                               selection_name = "drug_001",
#'                               group_var = "Tissue_grp")
#'
#' plot_boxplot_metric_sa_by_grp(dt_metrics,
#'                               selection_var = "DrugName",
#'                               selection_name = "drug_011",
#'                               group_var = "Tissue",
#'                               with_inf = TRUE)
#'
#' plot_boxplot_metric_sa_by_grp(dt_metrics,
#'                               selection_var = "DrugName",
#'                               selection_name = "drug_011",
#'                               group_var = "Tissue",
#'                               named_n = 0)
#'
#' plot_boxplot_metric_sa_by_grp(dt_metrics,
#'                               selection_var = "DrugName",
#'                               selection_name = "drug_011",
#'                               group_var = "Tissue",
#'                               grouped_flag = TRUE)
#'
#' plot_boxplot_metric_sa_by_grp(dt_metrics,
#'                               selection_var = "DrugName",
#'                               selection_name = "drug_011",
#'                               group_var = "Tissue",
#'                               colors_vec = c("darkblue", "deeppink"))
#'
#' plot_boxplot_metric_sa_by_grp(dt_metrics,
#'                               selection_var = "DrugName",
#'                               selection_name = "drug_001",
#'                               group_var = "Tissue_grp",
#'                               grouped_flag = TRUE,
#'                               group_names = c("tissue_w", "tissue_other"),
#'                               colors_vec = c("black", "gold"))
#'
#' @export
plot_boxplot_metric_sa_by_grp <- function(
    dt_metrics,
    selection_var,
    selection_name,
    group_var,
    group_names = NULL,
    normalization_type = NULL,
    metric = "xc50",
    fit_source = "gDR",
    named_n = 5,
    named_n_mode = "bottom",
    grouped_flag = FALSE,
    colors_vec = NULL,
    with_inf = FALSE
) {

  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  numeric_columns <- names(dt_metrics)[vapply(dt_metrics, is.numeric, logical(1))]

  checkmate::assert_data_table(dt_metrics)
  checkmate::assert_choice(selection_var, choices = c(cellline_name, drug_name))

  # point data
  if (selection_var == cellline_name) {
    point_var <- drug_name
  } else if (selection_var == drug_name) {
    point_var <- cellline_name
  }

  checkmate::assert_string(selection_name)
  checkmate::assert_choice(selection_name, choices = as.character(unique(dt_metrics[[selection_var]])))
  checkmate::assert_string(group_var)
  checkmate::assert_choice(
    group_var,
    choices = names(dt_metrics)[!names(dt_metrics) %in% c(numeric_columns, cellline_name, drug_name)])
  if (is.factor(group_names)) group_names <- as.character(group_names)
  checkmate::assert_character(group_names, null.ok = TRUE)
  checkmate::assert_subset(group_names, choices = as.character(unique(dt_metrics[[group_var]])), empty.ok = TRUE)
  normalization_type <- .resolve_normalization_type(normalization_type, dt_metrics, NULL)
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_metrics),
                          must.include = c(cellline_name, drug_name, group_var, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_number(named_n, lower = 0)
  checkmate::assert_string(named_n_mode)
  checkmate::assert_choice(named_n_mode, choices = c("top", "bottom"))
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_flag(with_inf)
  settings <- .get_boxplot_settings()

  dt_met <- .filter_boxplot_data(dt_metrics, normalization_type, fit_source)
  # filter by selection
  dt_met <- dt_met[get(selection_var) == selection_name, ]
  # select min required data for plotting
  dt_met <- dt_met[, c(group_var, point_var, metric), with = FALSE]

  # update group (it depends on user choice for `group_names` and `selection_name`)
  groups <- .resolve_boxplot_groups(dt_met, group_var, group_names)
  dt_met <- groups$dt
  group_names <- groups$group_names

  # log10 for xc50
  if (metric == "xc50") {
    dt_met[get(metric) >= 0, (metric) := log10(get(metric))]
  }

  if (all(is.na(dt_met[[metric]]))) {
    caption_info <- "All values for selected metric are NAs."
  } else if (all(is.infinite(dt_met[[metric]]))) {
    caption_info <- "All values for selected metric are infinite."
  } else {
    caption_info <- NULL
  }

  # handle -Inf (NA will be not shown on boxplots when with_inf = FALSE)
  if (!with_inf) {
    dt_met[is.infinite(get(metric)), (metric) := NA]
  }

  # coloring points by rank; only rows with a value can be labeled
  ranked <- .set_boxplot_rank_labels(dt_met, metric, point_var, named_n, named_n_mode,
                                     named_n_max = NROW(dt_met[!is.na(get(metric)), ]))
  dt_met <- ranked$dt

  # plot
  plt_title <- sprintf("%s for %s by %s",
                       gDRplots::get_hm_title(metric, normalization_type), selection_name, group_var)

  dt_met_lbl <- data.table::copy(dt_met)[!is.na(get(metric)), ]
  data.table::setorderv(dt_met, group_var)
  dt_met[[group_var]] <- factor(dt_met[[group_var]], levels = group_names)

  if (grouped_flag) {
    fill_colors <- .resolve_group_colors(group_names_requested = groups$group_names_requested,
                                         group_names = group_names,
                                         colors_vec = colors_vec)
    plt <- .plot_boxplot_by_group(dt_met, group_var, metric, fill_colors, settings)
  } else {
    fill_color <- .get_boxplot_fill_color(colors_vec, settings$boxplot_fill)
    plt <- .plot_boxplot_plain(dt_met, group_var, metric, fill_color, settings, na_rm = TRUE)
  }

  plt <- .add_boxplot_rank_layers(plt, dt_met_lbl, group_var, metric, ranked$named_n, settings)

  plt <- plt +
    ggplot2::labs(title = plt_title,
                  y = get_hm_title(metric, normalization_type),
                  x = "",
                  caption = caption_info)
  plt <- .add_boxplot_theme(plt)

  return(plt)
}


#' Plot box plots for metric for combo data grouped by selected variable
#'
#' @inheritParams plot_boxplot_metric_sa
#'
#' @param dt_scores \code{data.table} representing data from the \code{scores} assay,
#'   outputted by \code{gDRutils::convert_se_assay_to_dt(se, "scores")}
#'   and combo \code{SummarizedExperiment}
#' @param group_var string name of group variable; one of: \code{"CellLineName"} or \code{"DrugName"};
#'   for \code{group_var} set as \code{"DrugName"} points will be grouped by drug
#'   combinations \code{"DrugName"} x \code{"DrugName_2"}
#' @param metric string name of the combo metric, any numeric column of \code{dt_scores};
#'   e.g. "hsa_score" ("Bliss Excess GR" or "Bliss Excess RV" - respectively
#'   depending on \code{normalization_type}), "bliss_score" ("Bliss Score GR" or "Bliss Score RV")
#'   or a column written by a custom fit, such as \code{beta} from MuSyC
#' @param fit_source string source name for metrics


#' @return \code{ggplot} object containing boxplots for selected combo metric
#'   grouped by \code{group_var}
#'
#' @keywords combo_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("combo")]]
#'
#' dt_scores <- gDRutils::convert_se_assay_to_dt(se = se,
#'                                               assay_name = "scores")
#'
#' plot_boxplot_metric_combo(dt_scores,
#'                           group_var = "DrugName")
#'
#' plot_boxplot_metric_combo(dt_scores,
#'                           group_var = "DrugName",
#'                           colored_pts_flag = TRUE,
#'                           colors_vec = "grey")
#'
#' plot_boxplot_metric_combo(dt_scores,
#'                           group_var = "CellLineName",
#'                           metric = "hsa_score",
#'                           normalization_type = "RV",
#'                           grouped_flag = TRUE)
#'
#' plot_boxplot_metric_combo(
#'   dt_scores,
#'   group_var = "CellLineName",
#'   metric = "hsa_score",
#'   grouped_flag = TRUE,
#'   colors_vec = c("deeppink", "darkblue"))
#'
#' @export
plot_boxplot_metric_combo <- function(
    dt_scores,
    group_var,
    normalization_type = NULL,
    metric = "hsa_score",
    fit_source = "gDR",
    grouped_flag = FALSE,
    colored_pts_flag = FALSE,
    colors_vec = NULL
) {
  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  tissue <- gDRutils::get_env_identifiers("cellline_tissue")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  drug_name_2 <- gDRutils::get_env_identifiers("drug_name2")

  checkmate::assert_data_table(dt_scores)
  checkmate::assert_choice(group_var, choices = c(cellline_name, drug_name))

  # check input data
  if (group_var == cellline_name) {
    point_var <- "DrugCombination"
    col_var <- tissue
  } else if (group_var == drug_name) {
    point_var <- cellline_name
    group_var <- "DrugCombination"
    if (grouped_flag) message("Coloring box by group is not available for this scenario.")
    grouped_flag <- FALSE
    col_var <- NULL
  }

  normalization_type <- .resolve_normalization_type(
    normalization_type, dt_scores,
    gDRutils::get_supported_experiments("combo")
  )
  numeric_columns <- names(dt_scores)[vapply(dt_scores, is.numeric, logical(1))]
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_scores),
                          must.include = c(cellline_name, drug_name, drug_name_2, col_var, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_flag(colored_pts_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  settings <- .get_boxplot_settings()

  if (grouped_flag && colored_pts_flag) {
    message("Please, choose only one coloring option: either `grouped_flag` or `colored_pts_flag`.")
  }

  dt_sco_norm <- .filter_boxplot_data(dt_scores, normalization_type, fit_source)

  dt_sco <- dt_sco_norm[, c(cellline_name, drug_name, drug_name_2, col_var, metric), with = FALSE]
  dt_sco$DrugCombination <-
    paste(dt_sco[[drug_name]], "x", dt_sco[[drug_name_2]])

  group_label <- if (point_var == cellline_name) {
    "celllines"
  } else {
    "drug combinations"
  }
  plt_title <- sprintf("Number of unique %s: %s", group_label, NROW(unique(dt_sco[[point_var]])))

  if (grouped_flag) {
    data.table::setorderv(dt_sco, c(col_var, group_var))
    dt_sco[[group_var]] <- factor(dt_sco[[group_var]], levels = unique(dt_sco[[group_var]]))

    fill_colors <- .get_boxplot_category_colors(dt_sco, col_var, colors_vec)
    plt <- .plot_boxplot_by_category(dt_sco, group_var, metric, col_var, fill_colors, settings,
                                     na_rm_points = FALSE)
  } else {
    fill_color <- .get_boxplot_fill_color(colors_vec, settings$boxplot_fill)
    plt <- .plot_boxplot_plain(dt_sco, group_var, metric, fill_color, settings, na_rm = FALSE) +
      ggplot2::theme(legend.position = "none")
  }

  plt <- .add_boxplot_points(plt, dt_sco, point_var, colored_pts_flag, settings)

  plt <- plt +
    ggplot2::labs(title = plt_title,
                  y = get_hm_title(metric, normalization_type),
                  x = "")
  plt <- .add_boxplot_theme(plt)

  return(plt)
}

#' Plot box plots for metric for combo data grouped by cell line names
#'
#' @inheritParams plot_boxplot_metric_combo
#'
#' @return \code{ggplot} object containing boxplots for selected combo metric
#'   grouped by cell line names
#'
#' @keywords combo_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("combo")]]
#'
#' dt_scores <- gDRutils::convert_se_assay_to_dt(se = se,
#'                                               assay_name = "scores")
#'
#' plot_boxplot_metric_combo_by_CLs(dt_scores)
#'
#' plot_boxplot_metric_combo_by_CLs(dt_scores,
#'                                  normalization_type = "RV",
#'                                  grouped_flag = TRUE)
#'
#' plot_boxplot_metric_combo_by_CLs(dt_scores,
#'                                  metric = "bliss_score",
#'                                  colors_vec = "gold")
#'
#' plot_boxplot_metric_combo_by_CLs(
#'   dt_scores,
#'   metric = "bliss_score",
#'   colored_pts_flag = TRUE)
#'
#' plot_boxplot_metric_combo_by_CLs(
#'   dt_scores,
#'   metric = "hsa_score",
#'   normalization_type = "RV",
#'   grouped_flag = TRUE,
#'   colors_vec = c("tomato", "darkgreen", "orange", "darkblue"))
#'
#' @export
plot_boxplot_metric_combo_by_CLs <- function(
    dt_scores,
    normalization_type = NULL,
    metric = "hsa_score",
    fit_source = "gDR",
    grouped_flag = FALSE,
    colored_pts_flag = FALSE,
    colors_vec = NULL
) {

  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  tissue <- gDRutils::get_env_identifiers("cellline_tissue")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  drug_name_2 <- gDRutils::get_env_identifiers("drug_name2")

  checkmate::assert_data_table(dt_scores)
  normalization_type <- .resolve_normalization_type(
    normalization_type, dt_scores,
    gDRutils::get_supported_experiments("combo")
  )
  numeric_columns <- names(dt_scores)[vapply(dt_scores, is.numeric, logical(1))]
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_scores),
                          must.include = c(cellline_name, tissue, drug_name, drug_name_2, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_flag(colored_pts_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)

  plt <-
    plot_boxplot_metric_combo(
      dt_scores = dt_scores,
      group_var = cellline_name,
      normalization_type = normalization_type,
      metric = metric,
      fit_source = fit_source,
      grouped_flag = grouped_flag,
      colored_pts_flag = colored_pts_flag,
      colors_vec = colors_vec
    )

  return(plt)
}

#' Plot box plots for metric for combo data grouped by drug names
#'
#' @inheritParams plot_boxplot_metric_combo_by_CLs
#'
#' @return \code{ggplot} object containing boxplots for selected combo metric
#'    grouped by drug names
#'
#' @keywords combo_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("combo")]]
#'
#' dt_scores <- gDRutils::convert_se_assay_to_dt(se = se,
#'                                               assay_name = "scores")
#'
#' plot_boxplot_metric_combo_by_drugs(dt_scores)
#'
#' plot_boxplot_metric_combo_by_drugs(dt_scores,
#'                                    normalization_type = "RV",
#'                                    colors_vec = "gold")
#'
#' plot_boxplot_metric_combo_by_drugs(dt_scores,
#'                                    metric = "bliss_score",
#'                                    normalization_type = "RV",
#'                                    colored_pts_flag = TRUE)
#'
#' @export
plot_boxplot_metric_combo_by_drugs <- function(
    dt_scores,
    normalization_type = NULL,
    metric = "hsa_score",
    fit_source = "gDR",
    colored_pts_flag = FALSE,
    colors_vec = NULL
) {

  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  drug_name_2 <- gDRutils::get_env_identifiers("drug_name2")

  checkmate::assert_data_table(dt_scores)
  normalization_type <- .resolve_normalization_type(
    normalization_type, dt_scores,
    gDRutils::get_supported_experiments("combo")
  )
  numeric_columns <- names(dt_scores)[vapply(dt_scores, is.numeric, logical(1))]
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_scores),
                          must.include = c(cellline_name, drug_name, drug_name_2, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_flag(colored_pts_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)

  plt <-
    plot_boxplot_metric_combo(
      dt_scores = dt_scores,
      group_var = drug_name,
      normalization_type = normalization_type,
      metric = metric,
      fit_source = fit_source,
      grouped_flag = FALSE,
      colored_pts_flag = colored_pts_flag,
      colors_vec = colors_vec
    )

  return(plt)
}

#' Plot box plots for metric for combo data grouped by selected variable
#'
#' @inheritParams plot_boxplot_metric_combo
#'
#' @param selection_var string name of selected main variable - one value from column
#'    \code{"CellLineName"} or \code{"DrugName"}
#' @param selection_name string name of selected variable value from column \code{selection_var}
#'    to filter data for plotting
#' @param group_var string name of group variable; should to be not numeric variable from \code{dt_metrics}
#'    different than \code{selection_var} and not containing unique values for each row
#' @param group_names character vector with names to subset from column \code{group_var};
#'    if \code{NULL} then all values will be plotted
#' @param named_n number of points to label based on the highest or lowest \code{metric} values;
#'    if \code{group_var} is \code{"DrugName"}, points are labeled by \code{"CellLineName"}
#'    and similarly vice versa
#' @param named_n_mode string determines whether the labels are applied to the highest or lowest
#'    values of \code{metric}; one of: \code{"top"} or \code{"bottom"}
#' @param grouped_flag logical flag whether the boxplots should be colored by \code{group_var}
#' @param colors_vec character vector of colors (name or hex value), matched to
#'    \code{group_names} by position (1st color = 1st name) when \code{grouped_flag = TRUE},
#'    independent of final plot order; missing/invalid/extra entries fall back to the default
#'    palette per group. If \code{grouped_flag = FALSE}, only the first color is used.
#'
#' @return \code{ggplot} object containing boxplots for selected combo metric
#'   grouped by selected variable
#'
#' @keywords combo_plots
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("combo_matrix")
#' se <- mae[[gDRutils::get_supported_experiments("combo")]]
#'
#' dt_scores <- gDRutils::convert_se_assay_to_dt(se = se,
#'                                               assay_name = "scores")
#' invisible(dt_scores[, Tissue_grp := data.table::fifelse(Tissue == "tissue_w",
#'                                                         "tissue_w",
#'                                                         "tissue_other")])
#'
#' plot_boxplot_metric_combo_by_grp(dt_scores,
#'                                  selection_var = "DrugName",
#'                                  selection_name = c("drug_001", "drug_021"),
#'                                  group_var = "Tissue")
#'
#' plot_boxplot_metric_combo_by_grp(dt_scores,
#'                                  selection_var = "DrugName",
#'                                  selection_name = c("drug_001", "drug_021"),
#'                                  group_var = "Tissue_grp",
#'                                  grouped_flag = TRUE,
#'                                  colors_vec = c("darkblue", "deeppink"))
#'
#' plot_boxplot_metric_combo_by_grp(dt_scores,
#'                                  selection_var = "DrugName",
#'                                  selection_name = c("drug_011", "drug_021"),
#'                                  group_var = "Tissue",
#'                                  grouped_flag = TRUE)
#'
#' plot_boxplot_metric_combo_by_grp(dt_scores,
#'                                  selection_var = "DrugName",
#'                                  selection_name = c("drug_011", "drug_021"),
#'                                  group_var = "Tissue",
#'                                  colors_vec = c("darkblue", "orange"))
#'
#' plot_boxplot_metric_combo_by_grp(dt_scores,
#'                                  selection_var = "DrugName",
#'                                  selection_name = c("drug_001", "drug_021"),
#'                                  group_var = "Tissue_grp",
#'                                  grouped_flag = TRUE,
#'                                  group_names = c("tissue_w", "tissue_other"),
#'                                  colors_vec = c("black", "gold"))
#'
#' @export
plot_boxplot_metric_combo_by_grp <- function(
    dt_scores,
    selection_var,
    selection_name,
    group_var,
    group_names = NULL,
    normalization_type = NULL,
    metric = "hsa_score",
    fit_source = "gDR",
    named_n = 5,
    named_n_mode = "top",
    grouped_flag = FALSE,
    colors_vec = NULL
) {
  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  drug_name_2 <- gDRutils::get_env_identifiers("drug_name2")
  numeric_columns <- names(dt_scores)[vapply(dt_scores, is.numeric, logical(1))]

  checkmate::assert_data_table(dt_scores)
  checkmate::assert_choice(selection_var, choices = c(cellline_name, drug_name))

  # check input data
  if (selection_var == cellline_name) {
    checkmate::assert_string(selection_name)
    checkmate::assert_choice(selection_name, choices = as.character(unique(dt_scores[[selection_var]])))
    point_var <- "DrugCombination"
  } else if (selection_var == drug_name) {
    checkmate::assert_character(selection_name, len = 2, any.missing = FALSE)
    checkmate::assert_true(
      NROW(dt_scores[(get(drug_name) == selection_name[1] & get(drug_name_2) == selection_name[2]) |
                       (get(drug_name) == selection_name[2] & get(drug_name_2) == selection_name[1])]) > 1)
    point_var <- cellline_name
  }
  checkmate::assert_string(group_var)
  checkmate::assert_choice(
    group_var,
    choices = names(dt_scores)[!names(dt_scores) %in% c(numeric_columns, cellline_name, drug_name, drug_name_2)])
  if (is.factor(group_names)) group_names <- as.character(group_names)
  checkmate::assert_character(group_names, null.ok = TRUE)
  checkmate::assert_subset(group_names, choices = as.character(unique(dt_scores[[group_var]])), empty.ok = TRUE)
  normalization_type <- .resolve_normalization_type(
    normalization_type, dt_scores,
    gDRutils::get_supported_experiments("combo")
  )
  checkmate::assert_choice(metric, choices = numeric_columns)
  checkmate::assert_names(names(dt_scores),
                          must.include = c(cellline_name, drug_name, drug_name_2, group_var, metric))
  checkmate::assert_string(fit_source, null.ok = TRUE)
  checkmate::assert_number(named_n, lower = 0)
  checkmate::assert_string(named_n_mode)
  checkmate::assert_choice(named_n_mode, choices = c("top", "bottom"))
  checkmate::assert_flag(grouped_flag)
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  settings <- .get_boxplot_settings()

  dt_sco <- .filter_boxplot_data(dt_scores, normalization_type, fit_source)
  # filter by selection
  if (selection_var == cellline_name) {
    dt_sco <- dt_sco[get(selection_var) == selection_name, ]
  } else {
    dt_sco <-
      dt_sco[(get(drug_name) == selection_name[1] & get(drug_name_2) == selection_name[2]) |
               (get(drug_name) == selection_name[2] & get(drug_name_2) == selection_name[1])]
  }
  dt_sco$DrugCombination <-
    paste(dt_sco[[drug_name]], "x", dt_sco[[drug_name_2]])
  # select min required data for plotting
  dt_sco <- dt_sco[, c(group_var, point_var, metric), with = FALSE]

  # update group (it depends on user choice for `group_names` and `selection_name`)
  groups <- .resolve_boxplot_groups(dt_sco, group_var, group_names)
  dt_sco <- groups$dt
  group_names <- groups$group_names

  # coloring points by rank; every row can be labeled
  ranked <- .set_boxplot_rank_labels(dt_sco, metric, point_var, named_n, named_n_mode,
                                     named_n_max = NROW(dt_sco))
  dt_sco <- ranked$dt

  # plot
  plt_title <- sprintf("%s for %s by %s",
                       gDRplots::get_hm_title(metric, normalization_type),
                       paste(selection_name, collapse = " x "),
                       group_var)

  dt_sco_lbl <- data.table::copy(dt_sco)[!is.na(get(metric)), ]
  data.table::setorderv(dt_sco, group_var)
  dt_sco[[group_var]] <- factor(dt_sco[[group_var]], levels = group_names)

  if (grouped_flag) {
    fill_colors <- .resolve_group_colors(group_names_requested = groups$group_names_requested,
                                         group_names = group_names,
                                         colors_vec = colors_vec)
    plt <- .plot_boxplot_by_group(dt_sco, group_var, metric, fill_colors, settings)
  } else {
    fill_color <- .get_boxplot_fill_color(colors_vec, settings$boxplot_fill)
    plt <- .plot_boxplot_plain(dt_sco, group_var, metric, fill_color, settings, na_rm = FALSE)
  }

  plt <- .add_boxplot_rank_layers(plt, dt_sco_lbl, group_var, metric, ranked$named_n, settings)

  plt <- plt +
    ggplot2::labs(title = plt_title,
                  y = get_hm_title(metric, normalization_type),
                  x = "")
  plt <- .add_boxplot_theme(plt)

  return(plt)
}
