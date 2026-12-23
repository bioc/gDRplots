#' Plot dose-response curves of a co-dilution or co-treatment drug pair
#'
#' Draws one panel per cell line with the curves of one drug pair of a combination experiment:
#' \itemize{
#'   \item \code{layout = "codilution"}: the pair at one dose ratio, along the total
#'     concentration of both drugs, next to each drug alone;
#'   \item \code{layout = "cotreatment"}: the diluted drug alone and at each fixed
#'     concentration of the other drug.
#' }
#' A curve has the same colour in every panel and the panels share one legend. A cell line
#' without data for the pair is left out with a warning. The argument names follow
#' \code{\link{plot_dose_response_combo}}.
#'
#' @param dt_metrics data.table representing data from the \code{Metrics} assay,
#'    outputted by \code{gDRutils::convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)}
#'    and combination \code{SummarizedExperiment}
#' @param dt_average data.table representing data from the \code{Averaged} assay,
#'    outputted by \code{gDRutils::convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)}
#'    and combination \code{SummarizedExperiment}
#' @param drug1_name string with the name of drug 1 of the pair (identifier \code{DrugName})
#' @param drug2_name string with the name of drug 2 of the pair (identifier \code{DrugName_2})
#' @param cellline_name_vec character vector with the cell lines to plot, one panel each
#' @param layout string with the layout of the pair, \code{"codilution"} or
#'    \code{"cotreatment"} (see \code{gDRutils::get_combo_layout})
#' @param ratio numeric dose ratio (drug 2 / drug 1) of a co-dilution; can be \code{NULL} when
#'    the pair has one ratio. Ratios are compared after the rounding of the co-dilution fits,
#'    \code{gDRutils::round_concentration(ratio, ndigit = 1)}. Used only with
#'    \code{layout = "codilution"}.
#' @param fixed_drug string with the drug held at fixed concentrations in a co-treatment,
#'    \code{"drug_2"} (default) or \code{"drug_1"}. Used only with \code{layout = "cotreatment"}.
#' @param normalization_type string with the normalization type to plot, or \code{NULL} (default) for
#'   the first one of the experiment type: the first value its fit profile slices by, which is "GR"
#'   for the built-in types. A type that the experiment type does not declare is an
#'   error; a declared one that is not in the rows gives a warning.
#' @param colors_vec character vector of colors (name or hex value), matched to the curves by
#'    position, or by name if fully named; missing entries fall back to the default palette.
#'    By default the co-dilution curves take the default palette (\code{\link{get_qual_colors}})
#'    and the co-treatment curves the palette of the co-treatment curves of
#'    \code{\link{plot_dose_response_combo}}, from dark (the diluted drug alone) to light
#'    (the highest fixed concentration).
#' @param fit_source string source name for metrics
#' @param ncol integer number of columns of panels
#' @param experiment_type string with the name or the key of an experiment type registered in gDRutils
#'    (for example \code{"combination"} or \code{"combo"}), to label the response axis with the label that
#'    the type declares for \code{normalization_type}; see \code{\link{plot_dose_response_sa}}
#'
#' @section Concentration unit:
#' The units are read from the unit columns of \code{dt_metrics} and \code{dt_average}
#' (\code{gDRutils::get_unit_columns(c("concentration", "concentration2"))}), which
#' \code{gDRutils::convert_se_assay_to_dt(se, assay_name, include_units = TRUE)} adds from the units
#' that are stored with \code{se}. The label of the concentration axis has the unit of the drug that
#' is diluted: the diluted drug of a co-treatment, and each drug alone of a co-dilution. The title of
#' the legend of a co-treatment has the unit of the fixed drug. A co-dilution pair is drawn along
#' the sum of both concentrations, which needs one unit: a pair whose drugs have different units is
#' an error that asks for a conversion (\code{gDRutils::convert_concentration()}). The numbers are
#' not converted. A table without the unit columns is plotted as micromolar, with one warning per R
#' session; see \code{\link{plot_dose_response_sa}}. The unit is assumed in the same way when only
#' one of \code{dt_metrics} and \code{dt_average} has the unit columns.
#'
#' @section Errors:
#' A co-dilution pair whose concentrations are in more than one unit, as when its drugs have
#' different units, is an error of class \code{gDRplots_mixed_units} (also of classes \code{error}
#' and \code{condition}), with a message that asks for a conversion
#' (\code{gDRutils::convert_concentration()}). A caller can handle this case with
#' \code{tryCatch(..., gDRplots_mixed_units = function(e) ...)}; any other error is not of this class.
#'
#' @return \code{patchwork} object with one panel per cell line
#'
#' @keywords combo_plots
#' @examples
#' se <- gDRutils::get_synthetic_data("combo_2dose_nonoise")[[gDRutils::get_supported_experiments("combo")]]
#' rd <- SummarizedExperiment::rowData(se)
#' drugs <- unique(c(rd[["Gnumber"]], rd[["Gnumber_2"]]))
#' se <- gDRutils::set_drug_units(se, stats::setNames(rep("uM", length(drugs)), drugs))
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
#' dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)
#' plot_dose_response_combo_series(dt_metrics,
#'                                 dt_average,
#'                                 drug1_name = "drug_002",
#'                                 drug2_name = "drug_026",
#'                                 cellline_name_vec = unique(dt_metrics[["CellLineName"]]),
#'                                 layout = "cotreatment",
#'                                 normalization_type = "RV")
#'
#' se <- gDRutils::get_synthetic_data("combo_matrix_small")[[gDRutils::get_supported_experiments("combo")]]
#' rd <- SummarizedExperiment::rowData(se)
#' drugs <- unique(c(rd[["Gnumber"]], rd[["Gnumber_2"]]))
#' se <- gDRutils::set_drug_units(se, stats::setNames(rep("uM", length(drugs)), drugs))
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
#' dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)
#' plot_dose_response_combo_series(dt_metrics,
#'                                 dt_average,
#'                                 drug1_name = "drug_004",
#'                                 drug2_name = "drug_021",
#'                                 cellline_name_vec = unique(dt_metrics[["CellLineName"]]),
#'                                 layout = "codilution",
#'                                 ratio = 1,
#'                                 normalization_type = "RV")
#'
#' @export
plot_dose_response_combo_series <- function(dt_metrics,
                                            dt_average,
                                            drug1_name,
                                            drug2_name,
                                            cellline_name_vec,
                                            layout = "codilution",
                                            ratio = NULL,
                                            fixed_drug = "drug_2",
                                            normalization_type = NULL,
                                            colors_vec = NULL,
                                            fit_source = "gDR",
                                            ncol = 3L,  # nolint undesirable_function_linter.
                                            experiment_type = NULL) {

  drug_name <- gDRutils::get_env_identifiers("drug_name")
  drug_name_2 <- gDRutils::get_env_identifiers("drug_name2")
  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  conc <- gDRutils::get_env_identifiers("concentration")
  conc_2 <- gDRutils::get_env_identifiers("concentration2")
  id_cols <- list(drug_name = drug_name, drug_name_2 = drug_name_2, conc = conc, conc_2 = conc_2)

  checkmate::assert_data_table(dt_metrics)
  checkmate::assert_data_table(dt_average)
  checkmate::assert_string(drug1_name)
  checkmate::assert_string(drug2_name)
  checkmate::assert_character(cellline_name_vec, min.len = 1, any.missing = FALSE)
  checkmate::assert_choice(layout, choices = c("codilution", "cotreatment"))
  checkmate::assert_number(ratio, lower = 0, null.ok = TRUE)
  checkmate::assert_choice(fixed_drug, choices = c("drug_1", "drug_2"))
  normalization_type <- .resolve_normalization_type(
    normalization_type, dt_metrics,
    if (is.null(experiment_type)) gDRutils::get_supported_experiments("combo") else experiment_type
  )
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_string(fit_source)
  checkmate::assert_int(ncol, lower = 1) # nolint undesirable_function_linter.
  checkmate::assert_string(experiment_type, null.ok = TRUE)
  metrics_cols <- c(drug_name, drug_name_2, cellline_name, "normalization_type", "fit_source",
                    "dilution_drug", "cotrt_value")
  if (layout == "codilution") {
    metrics_cols <- c(metrics_cols, "ratio")
  }
  checkmate::assert_names(names(dt_metrics), must.include = metrics_cols)
  checkmate::assert_names(names(dt_average), must.include = c(drug_name, drug_name_2, cellline_name, conc, conc_2,
                                                              "normalization_type"))
  if (layout == "cotreatment" && !is.null(ratio)) {
    warning("'ratio' is used only with layout = \"codilution\" and is ignored")
  }
  if (layout == "codilution" && !missing(fixed_drug)) {
    warning("'fixed_drug' is used only with layout = \"cotreatment\" and is ignored")
  }

  pair_tables <- .get_pair_tables(dt_metrics = dt_metrics,
                                  dt_average = dt_average,
                                  drug1_name = drug1_name,
                                  drug2_name = drug2_name,
                                  id_cols = id_cols)
  if (layout == "codilution") {
    # the pair is drawn along the sum of both concentrations, so both drugs need one unit
    .get_axis_units(pair_tables,
                    roles = c("concentration", "concentration2"),
                    by = c(drug_name, drug_name_2))
    series <- .get_codilution_series(pair_tables = pair_tables,
                                     drug1_name = drug1_name,
                                     drug2_name = drug2_name,
                                     target_ratio = ratio,
                                     id_cols = id_cols)
  } else {
    # the title of the legend has the unit of the fixed drug, read before the series are built from the tables
    fixed_role <- if (fixed_drug == "drug_2") {
      "concentration2"
    } else {
      "concentration"
    }
    fixed_unit <- .get_axis_units(pair_tables, roles = fixed_role, by = c(drug_name, drug_name_2))
    series <- .get_cotreatment_series(pair_tables = pair_tables,
                                      drug1_name = drug1_name,
                                      drug2_name = drug2_name,
                                      fixed_drug = fixed_drug,
                                      id_cols = id_cols,
                                      fixed_unit = fixed_unit)
  }
  if (is.null(colors_vec)) {
    colors_vec <- series$colors
  }

  # a cell line without data would give a blank panel without legend
  cl_with_data <- unique(c(series$metrics[[cellline_name]], series$averaged[[cellline_name]]))
  cl_to_plot <- intersect(cellline_name_vec, cl_with_data)
  if (!length(cl_to_plot)) {
    stop(sprintf("no %s data for the pair '%s x %s' in the selected cell lines", layout, drug1_name, drug2_name))
  }
  cl_missing <- setdiff(cellline_name_vec, cl_with_data)
  if (length(cl_missing)) {
    warning(sprintf("no data for the pair '%s x %s' in the cell line(s): %s",
                    drug1_name, drug2_name, toString(cl_missing)))
  }

  # the fits of the requested source are selected here, so that a fit source without rows gives
  # one warning and not one for each cell line
  filter_expr <- substitute(normalization_type == norm_type & fit_source == fit_src,
                            list(norm_type = normalization_type, fit_src = fit_source))
  .warn_no_fit_source(series$metrics, normalization_type, fit_source)
  series$metrics <- series$metrics[eval(filter_expr)]

  # the series reuse plot_dose_response_sa(): each curve is a "drug" whose name is the series
  # label, so changes to how that function names, titles or filters drugs reach these plots too
  plots <- lapply(cl_to_plot, function(cl) {
    plot_dose_response_sa(series$metrics,
                          series$averaged,
                          selection_name = cl,
                          group_var = drug_name,
                          group_names = series$labels,
                          normalization_type = normalization_type,
                          colors_vec = colors_vec,
                          fit_source = fit_source,
                          keep_all_groups = TRUE,
                          experiment_type = experiment_type)
  })
  patchwork::wrap_plots(plots, ncol = ncol) + # nolint undesirable_function_linter.
    patchwork::plot_layout(guides = "collect") &
    # the guide title takes precedence over the scale name ("Drug") set by plot_dose_response_sa()
    ggplot2::guides(color = ggplot2::guide_legend(title = series$legend_title)) &
    ggplot2::theme(legend.position = "bottom")
}

#' Get the fits and averaged values of one drug pair
#'
#' @param dt_metrics data.table with the \code{Metrics} assay of a combination experiment
#' @param dt_average data.table with the \code{Averaged} assay of a combination experiment
#' @param drug1_name string with the name of drug 1 of the pair
#' @param drug2_name string with the name of drug 2 of the pair
#' @param id_cols named list with the identifier columns \code{drug_name}, \code{drug_name_2},
#'    \code{conc} and \code{conc_2}
#'
#' @return list with \code{metrics} and \code{averaged}, the rows of the two tables for the pair
#'
#' @keywords internal
.get_pair_tables <- function(dt_metrics,
                             dt_average,
                             drug1_name,
                             drug2_name,
                             id_cols) {
  in_pair <- function(dt) {
    dt[[id_cols$drug_name]] == drug1_name & dt[[id_cols$drug_name_2]] == drug2_name
  }
  list(metrics = dt_metrics[in_pair(dt_metrics)],
       averaged = dt_average[in_pair(dt_average)])
}

#' Get the curves of a co-dilution drug pair
#'
#' Builds single-agent style tables with three curves, each under its own drug name: drug 1
#' alone, drug 2 alone and the pair at one dose ratio along the total concentration of both
#' drugs. The unit columns of drug 2 alone are those of drug 2, in the columns of drug 1, like its
#' concentrations. The pair has the unit of drug 1, which is the unit of drug 2: the total
#' concentration needs one unit, which \code{plot_dose_response_combo_series} checks.
#'
#' @param pair_tables list with the \code{metrics} and \code{averaged} rows of the pair,
#'    from \code{.get_pair_tables}
#' @param drug1_name string with the name of drug 1 of the pair
#' @param drug2_name string with the name of drug 2 of the pair
#' @param target_ratio numeric dose ratio (drug 2 / drug 1) of the co-dilution, or \code{NULL}
#'    when the pair has one ratio
#' @param id_cols named list with the identifier columns \code{drug_name}, \code{drug_name_2},
#'    \code{conc} and \code{conc_2}
#'
#' @return list with
#' \itemize{
#'   \item \code{metrics}: the fits of the three curves, with the curve label as drug name;
#'   \item \code{averaged}: the averaged values of the three curves, the pair at the total
#'     concentration of both drugs;
#'   \item \code{labels}: the curve labels, the legend entries in plotting order;
#'   \item \code{colors}: \code{NULL}, so the curves take the default palette;
#'   \item \code{legend_title}: \code{NULL}, the legend has no title.
#' }
#'
#' @keywords internal
.get_codilution_series <- function(pair_tables,
                                   drug1_name,
                                   drug2_name,
                                   target_ratio,
                                   id_cols) {
  drug_name <- id_cols$drug_name
  drug_name_2 <- id_cols$drug_name_2
  conc <- id_cols$conc
  conc_2 <- id_cols$conc_2

  # ratios are compared after the rounding that gDRcore applies to the co-dilution fits
  ratio_ndigit <- 1L
  ratio_key <- function(x) {
    gDRutils::round_concentration(x, ndigit = ratio_ndigit)
  }

  dt_met_pair <- pair_tables$metrics
  dt_avg_pair <- pair_tables$averaged
  is_codil <- dt_met_pair[["dilution_drug"]] == "codilution" & !is.na(dt_met_pair[["ratio"]])
  pair_ratios <- unique(ratio_key(dt_met_pair[["ratio"]][is_codil]))
  if (is.null(target_ratio)) {
    if (length(pair_ratios) != 1) {
      stop(sprintf("the pair '%s x %s' has %d co-dilution ratios, choose one with 'ratio'",
                   drug1_name, drug2_name, length(pair_ratios)))
    }
    target_key <- pair_ratios
  } else {
    target_key <- ratio_key(target_ratio)
    if (!target_key %in% pair_ratios) {
      stop(sprintf("no co-dilution fits with ratio %s for the pair '%s x %s'; the pair has: %s",
                   target_ratio, drug1_name, drug2_name, toString(sort(pair_ratios))))
    }
  }
  pair_label <- sprintf("%s + %s (1:%s)", drug1_name, drug2_name, round_to_unique_string(target_key))

  dt_met_drug_1 <- dt_met_pair[dilution_drug == "drug_1" & cotrt_value == 0]
  dt_met_drug_2 <- dt_met_pair[dilution_drug == "drug_2" & cotrt_value == 0]
  .copy_drug_2_to_drug_1(dt_met_drug_2, id_cols, c("drug_name", "unit"))
  dt_met_codil <- dt_met_pair[is_codil & ratio_key(dt_met_pair[["ratio"]]) == target_key]
  data.table::set(dt_met_codil, j = drug_name, value = pair_label)

  conc_1_vec <- dt_avg_pair[[conc]]
  conc_2_vec <- dt_avg_pair[[conc_2]]
  dt_avg_drug_1 <- dt_avg_pair[conc_1_vec > 0 & conc_2_vec == 0]
  dt_avg_drug_2 <- dt_avg_pair[conc_1_vec == 0 & conc_2_vec > 0]
  .copy_drug_2_to_drug_1(dt_avg_drug_2, id_cols, c("drug_name", "conc", "unit"))
  on_ratio <- conc_1_vec > 0 & conc_2_vec > 0
  on_ratio[on_ratio] <- ratio_key(conc_2_vec[on_ratio] / conc_1_vec[on_ratio]) == target_key
  dt_avg_codil <- dt_avg_pair[on_ratio]
  data.table::set(dt_avg_codil, j = drug_name, value = pair_label)
  data.table::set(dt_avg_codil, j = conc, value = dt_avg_codil[[conc]] + dt_avg_codil[[conc_2]])

  list(metrics = rbind(dt_met_drug_1, dt_met_drug_2, dt_met_codil, fill = TRUE),
       averaged = rbind(dt_avg_drug_1, dt_avg_drug_2, dt_avg_codil, fill = TRUE),
       labels = c(drug1_name, drug2_name, pair_label),
       colors = NULL,
       legend_title = NULL)
}

#' Get the curves of a co-treatment drug pair
#'
#' Builds single-agent style tables with one curve of the diluted drug per fixed concentration
#' of the other drug (including the diluted drug alone), each under its own drug name. The point
#' of a curve at concentration 0 of the diluted drug is the fixed drug alone at that
#' concentration, so each curve starts at the effect of the fixed drug.
#'
#' @param pair_tables list with the \code{metrics} and \code{averaged} rows of the pair,
#'    from \code{.get_pair_tables}
#' @param drug1_name string with the name of drug 1 of the pair
#' @param drug2_name string with the name of drug 2 of the pair
#' @param fixed_drug string with the drug held at fixed concentrations, \code{"drug_1"} or
#'    \code{"drug_2"}
#' @param id_cols named list with the identifier columns \code{drug_name}, \code{drug_name_2},
#'    \code{conc} and \code{conc_2}
#' @param fixed_unit string with the unit of the fixed drug, for the legend title; the default unit
#'    by default
#'
#' @return list with
#' \itemize{
#'   \item \code{metrics}: the fits of the curves, with the curve label as drug name;
#'   \item \code{averaged}: the averaged values of the curves, along the concentration of the
#'     diluted drug;
#'   \item \code{labels}: the curve labels, the legend entries in plotting order (the diluted
#'     drug alone first, then the fixed concentrations from low to high);
#'   \item \code{colors}: one colour per curve, from the palette of the co-treatment curves;
#'   \item \code{legend_title}: the legend title, with the unit of the fixed concentrations.
#' }
#'
#' @keywords internal
.get_cotreatment_series <- function(pair_tables,
                                    drug1_name,
                                    drug2_name,
                                    fixed_drug,
                                    id_cols,
                                    fixed_unit = gDRutils::get_default_concentration_unit()) {
  drug_name <- id_cols$drug_name
  conc <- id_cols$conc
  conc_2 <- id_cols$conc_2

  if (fixed_drug == "drug_2") {
    diluted <- "drug_1"
    diluted_name <- drug1_name
    fixed_name <- drug2_name
  } else {
    diluted <- "drug_2"
    diluted_name <- drug2_name
    fixed_name <- drug1_name
  }

  dt_met_series <- pair_tables$metrics[dilution_drug == diluted & !is.na(cotrt_value)]
  doses <- sort(unique(dt_met_series[["cotrt_value"]]))
  # one label per fixed concentration, with the precision that keeps them apart
  dose_labels <- ifelse(doses == 0,
                        sprintf("%s alone", diluted_name),
                        sprintf("%s + %s (%s)", diluted_name, fixed_name, round_to_unique_string(doses)))
  data.table::set(dt_met_series, j = drug_name, value = dose_labels[match(dt_met_series[["cotrt_value"]], doses)])

  dt_avg_series <- pair_tables$averaged
  if (diluted == "drug_1") {
    fixed_conc <- dt_avg_series[[conc_2]]
  } else {
    fixed_conc <- dt_avg_series[[conc]]
    # the concentrations and the units of the diluted drug 2 are in the columns of drug 1
    .copy_drug_2_to_drug_1(dt_avg_series, id_cols, c("conc", "unit"))
    .copy_drug_2_to_drug_1(dt_met_series, id_cols, "unit")
  }
  # fixed concentrations of the averaged values and of the fits are the same numbers
  # up to floating point, so they are matched after rounding
  dose_idx <- match(signif(fixed_conc, 6), signif(doses, 6))
  dt_avg_series <- dt_avg_series[!is.na(dose_idx)]
  data.table::set(dt_avg_series, j = drug_name, value = dose_labels[dose_idx[!is.na(dose_idx)]])

  dose_colors <- .get_combo_curves_colors(factor(dose_labels, levels = dose_labels))
  list(metrics = dt_met_series,
       averaged = dt_avg_series,
       labels = dose_labels,
       colors = unname(dose_colors),
       legend_title = .get_conc_axis_label(fixed_name, fixed_unit))
}

#' Copy columns of drug 2 into the columns of drug 1
#'
#' A curve of drug 2 alone, or of a diluted drug 2, is drawn like a curve of drug 1: along the
#' concentration column, with the unit of its drug. The columns are changed by reference, and a
#' column that \code{dt_series} does not have is left out (a table without unit columns has none).
#'
#' @param dt_series data.table with the columns of both drugs; changed by reference
#' @param id_cols named list with the identifier columns \code{drug_name}, \code{drug_name_2},
#'    \code{conc} and \code{conc_2}
#' @param what character vector with the columns to copy, from \code{"drug_name"} (the name),
#'    \code{"conc"} (the concentration) and \code{"unit"} (the unit and its source,
#'    \code{gDRutils::get_unit_columns()})
#'
#' @return \code{dt_series}, invisibly
#'
#' @keywords internal
.copy_drug_2_to_drug_1 <- function(dt_series,
                                   id_cols,
                                   what) {
  checkmate::assert_data_table(dt_series)
  checkmate::assert_subset(what, c("drug_name", "conc", "unit"))
  unit_cols <- gDRutils::get_unit_columns(c("concentration", "concentration2"))
  from_to <- list(
    drug_name = c(id_cols$drug_name_2, id_cols$drug_name),
    conc = c(id_cols$conc_2, id_cols$conc),
    unit = c(unit_cols$unit[["concentration2"]], unit_cols$unit[["concentration"]]),
    unit_source = c(unit_cols$unit_source[["concentration2"]], unit_cols$unit_source[["concentration"]])
  )
  if ("unit" %in% what) {
    what <- c(what, "unit_source")
  }
  for (key in what) {
    columns <- from_to[[key]]
    if (all(columns %in% names(dt_series))) {
      data.table::set(dt_series, j = columns[[2L]], value = dt_series[[columns[[1L]]]])
    }
  }
  invisible(dt_series)
}
