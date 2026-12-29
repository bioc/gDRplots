# Labels of the concentration axes and of the response axes.
#
# The unit of the concentrations of a drug is stored with the object that holds the values
# (gDRutils::get_drug_units()). A table made with
# gDRutils::convert_se_assay_to_dt(se, assay_name, include_units = TRUE) carries it in columns, so
# the plot functions read the unit from the rows that they draw (gDRutils::get_unit_columns() names
# the columns). The label of a normalization type is stored in the record of the experiment type
# (gDRutils::get_experiment_type()).

# State of the session: has the warning about tables without unit columns been given?
.units_state <- new.env(parent = emptyenv())
.units_state$assumed_warned <- FALSE

# The titles of the normalization types in a report, used when the registry has no label for them.
.NORMALIZATION_TITLES <- c(RV = "Relative Viability", GR = "GR Value")

#' Get the concentration units of the drugs on one axis
#'
#' Reads the unit of the concentrations from the unit columns of the rows that are drawn
#' (\code{\link[gDRutils:get_unit_columns]{gDRutils::get_unit_columns}}, added to a table by
#' \code{gDRutils::convert_se_assay_to_dt(..., include_units = TRUE)}). The rows of a drug that is
#' not drawn are not in \code{dt_drawn}, so its unit is not on the axis. A row without a drug in
#' the slot of a role has a missing unit, which gives no unit. The source columns are not read:
#' a unit with the source \code{assumed} is drawn as it is, and the warning about it is the one that
#' \code{\link[gDRutils:get_drug_units]{gDRutils::get_drug_units}} gives when the table is made.
#'
#' The columns are named after the concentration identifiers that are active when the function is
#' called, as the concentration columns of the table are. A table made from an object with other
#' identifiers is plotted under the identifiers of that object
#' (\code{\link[gDRutils:local_identifiers]{gDRutils::with_SE_identifiers}}); a table without the
#' columns that the active identifiers name has no unit, which is the case below.
#'
#' The units are written in their canonical spelling by
#' \code{\link[gDRutils:normalize_unit]{gDRutils::normalize_unit}}; an unknown unit is an error.
#'
#' The rows are in groups, one for each combination of the values of \code{by} (all the rows are one
#' group when \code{by} is \code{NULL}). A group is one curve, or one axis, so it has one unit: a
#' group with two units is an error, since the numbers of its concentrations are not of one scale.
#' The units of different groups are listed once each, because each curve keeps its own
#' concentrations.
#'
#' A table without the unit columns is plotted in the default unit
#' (\code{\link[gDRutils:get_default_concentration_unit]{gDRutils::get_default_concentration_unit}}),
#' with one warning of class \code{gDRplots_units_assumed} (also of class \code{gDR_units_assumed})
#' per R session. When nothing is drawn, the unit is the default unit.
#'
#' @section Errors:
#' A group with more than one unit is an error of class \code{gDRplots_mixed_units} (also of
#' classes \code{error} and \code{condition}). The plot functions of the package that draw
#' concentrations pass it on, so that a caller can handle this case with
#' \code{tryCatch(..., gDRplots_mixed_units = function(e) ...)} and let any other error stop.
#'
#' @param dt_drawn data.table, or a list of data.tables (\code{NULL} elements are skipped; \code{NULL}
#'   is a list without tables), with the rows that are drawn on the axis
#' @param roles character vector with the identifier roles of the concentrations that are on the
#'   axis, one or more of \code{"concentration"}, \code{"concentration2"} and
#'   \code{"concentration3"} (the drug slots of the table)
#' @param by character vector with the names of the columns that tell the curves, or the axes,
#'   apart; \code{NULL} (default) for one group
#'
#' @return character vector with the canonical units of the groups, each once, in alphabetical order
#'   (so that the label does not depend on the order of the rows); the default unit when no row has
#'   a unit
#'
#' @examples
#' \donttest{
#' se <- gDRutils::get_synthetic_data("small")[[gDRutils::get_supported_experiments("sa")]]
#' drugs <- unique(SummarizedExperiment::rowData(se)[["Gnumber"]])
#' se <- gDRutils::set_drug_units(se, stats::setNames(rep("nM", length(drugs)), drugs))
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
#' gDRplots:::.get_axis_units(dt_metrics, by = "DrugName")
#' }
#'
#' @keywords internal
.get_axis_units <- function(dt_drawn,
                            roles = "concentration",
                            by = NULL) {
  checkmate::assert_character(roles, any.missing = FALSE, min.len = 1L, unique = TRUE)
  checkmate::assert_character(by, any.missing = FALSE, unique = TRUE, null.ok = TRUE)
  if (is.null(dt_drawn)) {
    dt_drawn <- list()
  }
  if (data.table::is.data.table(dt_drawn)) {
    dt_drawn <- list(dt_drawn)
  }
  checkmate::assert_list(dt_drawn, types = c("data.table", "null"), .var.name = "dt_drawn")
  dt_drawn <- Filter(Negate(is.null), dt_drawn)
  default_unit <- gDRutils::get_default_concentration_unit()

  unit_cols <- unlist(gDRutils::get_unit_columns(roles)$unit, use.names = FALSE)
  absent <- unique(unlist(lapply(dt_drawn, function(dt) setdiff(unit_cols, names(dt)))))
  if (length(absent)) {
    if (!isTRUE(.units_state$assumed_warned)) {
      .units_state$assumed_warned <- TRUE
      warning(structure(
        class = c("gDRplots_units_assumed", "gDR_units_assumed", "warning", "condition"),
        list(message = sprintf(
          paste0("the table has no concentration-unit column (%s): the concentrations are plotted as %s, ",
                 "which is assumed and not read from the data. Make the table with ",
                 "gDRutils::convert_se_assay_to_dt(se, assay_name, include_units = TRUE) to plot the unit ",
                 "that the object stores. This warning is given once per R session."),
          toString(absent), default_unit
        ), call = NULL)
      ))
    }
    return(default_unit)
  }

  # the unit of each slot of each row, with the group of the row
  parts <- lapply(dt_drawn, function(dt) {
    checkmate::assert_names(names(dt), must.include = by, .var.name = "names(dt_drawn)")
    group <- if (length(by)) {
      do.call(paste, c(lapply(by, function(col) as.character(dt[[col]])), sep = " / "))
    } else {
      rep("all rows", NROW(dt))
    }
    list(unit = unlist(lapply(unit_cols, function(col) as.character(dt[[col]]))),
         group = rep(group, length(unit_cols)))
  })
  unit <- as.character(unlist(lapply(parts, function(part) part$unit)))
  group <- as.character(unlist(lapply(parts, function(part) part$group)))
  has_unit <- !is.na(unit)
  unit <- unit[has_unit]
  group <- group[has_unit]
  if (!length(unit)) {
    return(default_unit)
  }
  # one normalization for each distinct spelling
  spellings <- unique(unit)
  unit <- gDRutils::normalize_unit(spellings)[match(unit, spellings)]

  group_units <- lapply(split(unit, factor(group, levels = unique(group))), unique)
  mixed <- group_units[lengths(group_units) > 1L]
  if (length(mixed)) {
    stop(structure(
      class = c("gDRplots_mixed_units", "error", "condition"),
      list(message = sprintf(
        paste0("the concentrations drawn along one curve or one axis are in more than one unit: %s. ",
               "Convert them to one unit with gDRutils::convert_concentration() before the table is plotted."),
        toString(sprintf("'%s' (%s)", names(mixed), vapply(mixed, toString, character(1))))
      ), call = NULL)
    ))
  }
  sort(unique(unit), method = "radix")
}

#' Get the label of a concentration axis
#'
#' The text of the label is "\code{name} [\code{units}]", with the units written by
#' \code{\link[gDRutils:format_unit]{gDRutils::format_unit}} (the micro sign for the prefix
#' \code{u}). It is the label of the axes of the curves and of the heatmaps and of the titles of
#' the legends of the concentrations.
#'
#' @param name string with the name on the axis: the concentration column, or the drug
#' @param units character vector with the units on the axis, from \code{.get_axis_units}; several
#'   units are listed
#'
#' @return string with the label
#'
#' @examples
#' \donttest{
#' gDRplots:::.get_conc_axis_label("Concentration", "uM")
#' gDRplots:::.get_conc_axis_label("drug_001", c("nM", "uM"))
#' }
#'
#' @keywords internal
.get_conc_axis_label <- function(name,
                                 units) {
  checkmate::assert_string(name)
  checkmate::assert_character(units, any.missing = FALSE, min.len = 1L)
  sprintf("%s [%s]", name, toString(gDRutils::format_unit(units)))
}

#' Get the ticks of the log10 concentration axis
#'
#' The ticks are the decades from 1e-5 to 100 and the decades beyond them that the range of the
#' data reaches, as the concentrations of a unit smaller than micromolar do. A range of more than
#' \code{max_ticks} decades has every n-th decade, counted back from the last decade, so that the
#' axis stays readable and ends on the highest decade of the range. The labels
#' have one scheme: the decades from 0.001 to 100 are written as decimal numbers and all the
#' others as powers of ten (\code{1e-5}, \code{1e3}).
#'
#' @param view numeric vector of length two, with the finite range of the axis in log10 units
#' @param max_ticks integer, the largest number of ticks
#'
#' @return list with \code{breaks} (the decades) and \code{labels} (their text)
#'
#' @examples
#' \donttest{
#' gDRplots:::.get_conc_axis_ticks(c(-3.5, 2.5))
#' gDRplots:::.get_conc_axis_ticks(c(-0.5, 4.5))
#' }
#'
#' @keywords internal
.get_conc_axis_ticks <- function(view,
                                 max_ticks = 15L) {
  checkmate::assert_numeric(view, any.missing = FALSE, finite = TRUE, len = 2L)
  checkmate::assert_int(max_ticks, lower = 2L)
  decades <- seq(min(-5, ceiling(view[1])), max(2, floor(view[2])))
  if (length(decades) > max_ticks) {
    # the stride counts back from the last decade, so that the axis ends on it
    stride <- ceiling(length(decades) / max_ticks)
    decades <- decades[rev(seq(length(decades), 1L, by = -stride))]
  }
  labels <- vapply(decades, function(decade) {
    if (decade >= -3 && decade <= 2) {
      format(10 ^ decade, scientific = FALSE, trim = TRUE)
    } else {
      sprintf("1e%d", decade)
    }
  }, character(1))
  list(breaks = decades, labels = labels)
}

#' Get the label of a normalization type
#'
#' The label is the one that the record of the experiment type declares for the normalization type
#' (\code{\link[gDRutils:get_experiment_type]{gDRutils::get_experiment_type}}). \code{fallback} is
#' returned when no experiment type is given, or when the type does not declare the id. A type that
#' is not registered gives a warning and \code{fallback}; any other error of the registry is not
#' caught.
#'
#' The label is plain text. A Markdown header that shows it has to escape it, which the plot axes
#' do not need.
#'
#' @param normalization_type string with the id of the normalization type, for example \code{"GR"}
#' @param experiment_type string with the name or the key of an experiment type registered in
#'   gDRutils (the built-in types are listed by
#'   \code{\link[gDRutils:get_supported_experiments]{gDRutils::get_supported_experiments}}), or
#'   \code{NULL}
#' @param fallback string returned when there is no label, the id by default
#'
#' @return string with the label
#'
#' @examples
#' \donttest{
#' gDRplots:::.get_normalization_label("GR")
#' gDRplots:::.get_normalization_label("GR", gDRutils::get_supported_experiments("sa"))
#' }
#'
#' @keywords internal
.get_normalization_label <- function(normalization_type,
                                     experiment_type = NULL,
                                     fallback = normalization_type) {
  checkmate::assert_string(normalization_type)
  checkmate::assert_string(experiment_type, null.ok = TRUE)
  checkmate::assert_string(fallback)
  if (is.null(experiment_type)) {
    return(fallback)
  }
  registered <- gDRutils::get_experiment_types()
  known <- c(names(registered), vapply(registered, function(record) record[["key"]], character(1)))
  if (!experiment_type %in% known) {
    warning(sprintf("the experiment type '%s' is not registered, so '%s' is labelled '%s'",
                    experiment_type, normalization_type, fallback), call. = FALSE)
    return(fallback)
  }
  declared <- gDRutils::get_experiment_type(experiment_type)[["normalizations"]]
  ids <- vapply(declared, function(entry) as.character(entry[["id"]])[1L], character(1))
  hit <- match(normalization_type, ids)
  if (is.na(hit)) {
    return(fallback)
  }
  label <- declared[[hit]][["label"]]
  if (!is.character(label) || length(label) != 1L || is.na(label) || !nzchar(label)) {
    return(fallback)
  }
  label
}

#' Get the label of a metric
#'
#' The label is the one that the record of the experiment type declares for the metric (the
#' \code{metrics} field of \code{\link[gDRutils:get_experiment_type]{gDRutils::get_experiment_type}})
#' and the normalization type, when the entry applies to it. Otherwise it is the name that
#' \code{\link[gDRutils:prettify_flat_metrics]{gDRutils::prettify_flat_metrics}} gives to
#' \code{<metric>_<normalization_type>}, the label of the plots before the types were registered.
#' \code{xc50} is drawn on a log10 scale, so its label says so. A type that is not registered gives a
#' warning and the fallback.
#'
#' @param metric string with the name of the metric column, for example \code{"xc50"}
#' @param normalization_type string with the id of the normalization type
#' @param experiment_type string with the name or the key of an experiment type registered in
#'   gDRutils, or \code{NULL}
#'
#' @return string with the label
#'
#' @examples
#' \donttest{
#' gDRplots:::.get_metric_label("xc50", "GR")
#' gDRplots:::.get_metric_label("x_max", "RV", gDRutils::get_supported_experiments("sa"))
#' }
#'
#' @keywords internal
.get_metric_label <- function(metric, normalization_type, experiment_type = NULL) {
  checkmate::assert_string(metric)
  checkmate::assert_string(normalization_type)
  checkmate::assert_string(experiment_type, null.ok = TRUE)
  label <- gDRutils::prettify_flat_metrics(sprintf("%s_%s", metric, normalization_type), human_readable = TRUE)
  if (!is.null(experiment_type)) {
    registered <- gDRutils::get_experiment_types()
    known <- c(names(registered), vapply(registered, function(record) record[["key"]], character(1)))
    if (!experiment_type %in% known) {
      warning(sprintf("the experiment type '%s' is not registered, so '%s' is labelled '%s'",
                      experiment_type, metric, label), call. = FALSE)
    } else {
      for (entry in gDRutils::get_experiment_type(experiment_type)[["metrics"]]) {
        applies <- !length(entry[["normalizations"]]) || normalization_type %in% entry[["normalizations"]]
        declared <- entry[["label"]]
        if (identical(entry[["name"]], metric) && applies && is.character(declared) && length(declared) == 1L &&
            !is.na(declared) && nzchar(declared)) {
          label <- declared
          break
        }
      }
    }
  }
  if (metric == "xc50") sprintf("log10(%s)", label) else label
}
