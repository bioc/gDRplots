#' Plot dose-response curves of a co-dilution or co-treatment drug pair
#'
#' Draws one panel per cell line with the curves of one drug pair of a combination experiment:
#' \itemize{
#'   \item \code{layout = "codilution"}: the pair at one dose ratio, along the total
#'     concentration of both drugs, next to each drug alone;
#'   \item \code{layout = "cotreatment"}: the diluted drug alone and at each fixed
#'     concentration of the other drug.
#' }
#' A curve has the same colour in every panel and the panels share one legend.
#'
#' @param dt_metrics data.table representing data from the \code{Metrics} assay,
#'    outputted by \code{gDRutils::convert_se_assay_to_dt(se, "Metrics")}
#'    and combination \code{SummarizedExperiment}
#' @param dt_average data.table representing data from the \code{Averaged} assay,
#'    outputted by \code{gDRutils::convert_se_assay_to_dt(se, "Averaged")}
#'    and combination \code{SummarizedExperiment}
#' @param drug_name string with the name of drug 1 of the pair (\code{DrugName})
#' @param drug_name_2 string with the name of drug 2 of the pair (\code{DrugName_2})
#' @param cellline_names character vector with the cell lines to plot, one panel each
#' @param layout string with the layout of the pair, \code{"codilution"} or
#'    \code{"cotreatment"} (see \code{gDRutils::get_combo_layout})
#' @param ratio numeric dose ratio (drug 2 / drug 1) of a co-dilution; can be \code{NULL}
#'    when the pair has one ratio
#' @param fixed_drug string with the drug held at fixed concentrations in a co-treatment,
#'    \code{"drug_2"} (default) or \code{"drug_1"}
#' @param normalization_type string with normalization_types to be selected
#'                           one of: "GR" ("GRvalue") or "RV" ("RelativeViability")
#' @param colors_vec character vector of colors (name or hex value), matched to the curves
#'    by position or by name if fully named; by default the co-treatment curves go from grey
#'    (the diluted drug alone) to dark red (the highest fixed concentration)
#' @param fit_source string source name for metrics
#' @param n_col integer number of columns of panels
#'
#' @return \code{patchwork} object with one panel per cell line
#'
#' @keywords combo_plots
#' @examples
#' se <- gDRutils::get_synthetic_data("combo_2dose_nonoise")[[gDRutils::get_supported_experiments("combo")]]
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#' dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
#' plot_dose_response_combo_series(dt_metrics, dt_average,
#'                                 drug_name = "drug_002",
#'                                 drug_name_2 = "drug_026",
#'                                 cellline_names = unique(dt_metrics[["CellLineName"]]),
#'                                 layout = "cotreatment",
#'                                 normalization_type = "RV")
#'
#' se <- gDRutils::get_synthetic_data("combo_matrix_small")[[gDRutils::get_supported_experiments("combo")]]
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#' dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
#' plot_dose_response_combo_series(dt_metrics, dt_average,
#'                                 drug_name = "drug_004",
#'                                 drug_name_2 = "drug_021",
#'                                 cellline_names = unique(dt_metrics[["CellLineName"]]),
#'                                 layout = "codilution",
#'                                 ratio = 1,
#'                                 normalization_type = "RV")
#'
#' @export
plot_dose_response_combo_series <- function(dt_metrics,
                                            dt_average,
                                            drug_name,
                                            drug_name_2,
                                            cellline_names,
                                            layout = "codilution",
                                            ratio = NULL,
                                            fixed_drug = "drug_2",
                                            normalization_type = "GR",
                                            colors_vec = NULL,
                                            fit_source = "gDR",
                                            n_col = 3L) {
  checkmate::assert_data_table(dt_metrics)
  checkmate::assert_data_table(dt_average)
  checkmate::assert_string(drug_name)
  checkmate::assert_string(drug_name_2)
  checkmate::assert_character(cellline_names, min.len = 1, any.missing = FALSE)
  checkmate::assert_choice(layout, choices = c("codilution", "cotreatment"))
  checkmate::assert_number(ratio, lower = 0, null.ok = TRUE)
  checkmate::assert_choice(fixed_drug, choices = c("drug_1", "drug_2"))
  checkmate::assert_choice(normalization_type, choices = c("GR", "RV"))
  checkmate::assert_character(colors_vec, null.ok = TRUE)
  checkmate::assert_int(n_col, lower = 1)
  checkmate::assert_names(names(dt_metrics), must.include = c("dilution_drug", "cotrt_value"))

  view <- if (layout == "codilution") {
    .codilution_series_view(dt_metrics, dt_average, drug_name, drug_name_2, ratio)
  } else {
    .cotreatment_series_view(dt_metrics, dt_average, drug_name, drug_name_2, fixed_drug)
  }
  if (!NROW(view$metrics) && !NROW(view$averaged)) {
    stop(sprintf("no %s data for the pair '%s x %s'", layout, drug_name, drug_name_2))
  }
  if (is.null(colors_vec)) colors_vec <- view$colors

  plots <- lapply(cellline_names, function(cl) {
    plot_dose_response_sa(view$metrics, view$averaged,
                          selection_name = cl,
                          group_var = gDRutils::get_env_identifiers("drug_name"),
                          group_names = view$labels,
                          normalization_type = normalization_type,
                          colors_vec = colors_vec,
                          fit_source = fit_source,
                          keep_all_groups = TRUE) +
      ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_blank())
  })
  patchwork::wrap_plots(plots, ncol = n_col, guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

# Fits and averaged values of a co-dilution pair as single-agent style tables: drug 1 alone,
# drug 2 alone and the pair at one ratio along the total concentration, each under its own
# DrugName label
.codilution_series_view <- function(dt_metrics, dt_average, drug_name, drug_name_2, ratio) {
  dn <- gDRutils::get_env_identifiers("drug_name")
  dn2 <- gDRutils::get_env_identifiers("drug_name2")
  conc <- gDRutils::get_env_identifiers("concentration")
  conc_2 <- gDRutils::get_env_identifiers("concentration2")

  m <- dt_metrics[get(dn) == drug_name & get(dn2) == drug_name_2]
  ratios <- unique(m[dilution_drug == "codilution"][["ratio"]])
  if (is.null(ratio)) {
    if (length(ratios) != 1) {
      stop(sprintf("the pair '%s x %s' has %d co-dilution ratios, choose one with 'ratio'",
                   drug_name, drug_name_2, length(ratios)))
    }
    ratio <- ratios
  }
  pair_label <- sprintf("%s + %s (1:%s)", drug_name, drug_name_2, .format_conc(ratio))
  on_ratio <- function(r) !is.na(r) & r > 0 & abs(log10(r) - log10(ratio)) < 0.05

  m_1 <- m[dilution_drug == "drug_1" & cotrt_value == 0]
  m_2 <- m[dilution_drug == "drug_2" & cotrt_value == 0]
  m_2[, (dn) := get(dn2)]
  m_cd <- m[dilution_drug == "codilution" & on_ratio(ratio)]
  m_cd[, (dn) := pair_label]

  a <- dt_average[get(dn) == drug_name & get(dn2) == drug_name_2]
  a_1 <- a[get(conc) > 0 & get(conc_2) == 0]
  a_2 <- a[get(conc) == 0 & get(conc_2) > 0]
  a_2[, `:=`(c(dn, conc), list(get(dn2), get(conc_2)))]
  a_cd <- a[get(conc) > 0 & get(conc_2) > 0 & on_ratio(get(conc_2) / get(conc))]
  a_cd[, `:=`(c(dn, conc), list(pair_label, get(conc) + get(conc_2)))]

  list(metrics = rbind(m_1, m_2, m_cd, fill = TRUE),
       averaged = rbind(a_1, a_2, a_cd, fill = TRUE),
       labels = c(drug_name, drug_name_2, pair_label),
       colors = NULL)
}

# Fits and averaged values of a co-treatment pair as single-agent style tables: the diluted
# drug alone and at each fixed concentration of the other drug, each under its own DrugName label
.cotreatment_series_view <- function(dt_metrics, dt_average, drug_name, drug_name_2, fixed_drug) {
  dn <- gDRutils::get_env_identifiers("drug_name")
  dn2 <- gDRutils::get_env_identifiers("drug_name2")
  conc <- gDRutils::get_env_identifiers("concentration")
  conc_2 <- gDRutils::get_env_identifiers("concentration2")

  diluted <- if (fixed_drug == "drug_2") "drug_1" else "drug_2"
  diluted_name <- if (diluted == "drug_1") drug_name else drug_name_2
  fixed_name <- if (diluted == "drug_1") drug_name_2 else drug_name
  series_label <- function(v) {
    ifelse(v == 0, sprintf("%s alone", diluted_name),
           sprintf("%s + %s %s \u00b5M", diluted_name, fixed_name, .format_conc(v)))
  }

  m <- dt_metrics[get(dn) == drug_name & get(dn2) == drug_name_2 & dilution_drug == diluted &
                    !is.na(cotrt_value)]
  doses <- sort(unique(m[["cotrt_value"]]))
  m[, (dn) := series_label(cotrt_value)]

  a <- data.table::copy(dt_average[get(dn) == drug_name & get(dn2) == drug_name_2])
  if (diluted == "drug_1") {
    a[, dose_ := get(conc_2)]
  } else {
    a[, dose_ := get(conc)]
    a[, (conc) := get(conc_2)]
  }
  a <- a[signif(dose_, 6) %in% signif(doses, 6)]
  a[, (dn) := series_label(dose_)][, dose_ := NULL]

  n_fixed <- sum(doses > 0)
  colors <- c(if (any(doses == 0)) "#525252",
              if (n_fixed) grDevices::colorRampPalette(c("#F4A582", "#67001F"))(n_fixed))
  list(metrics = m, averaged = a, labels = series_label(doses), colors = colors)
}

# Concentration or ratio for a label, with up to 2 significant digits
.format_conc <- function(x) {
  format(signif(x, 2), drop0trailing = TRUE, scientific = FALSE, trim = TRUE)
}
