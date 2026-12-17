# Helpers shared by the tests; testthat loads every helper-*.R file before it runs the tests.

# Factors of the second fit source made by add_second_fit_source(): its values of each of these
# columns are those of the first source times the factor.
SECOND_SOURCE_FACTORS <- c(ec50 = 10, r2 = 0.5, rss = 2)

# Metrics table with a second fit source.
# The rows of the table are copied under `src_name`, with the columns named by `factors` multiplied
# by their factors, so that the curves and the statistics of the two sources differ.
# Arguments: dt_metrics, data.table of the Metrics assay with the columns of `factors` and `fit_source`;
#   src_name, string with the name of the second source, not in the table yet;
#   factors, named numeric vector with the factor of each column, SECOND_SOURCE_FACTORS by default.
# Returns: the data.table with the rows of both sources, the first source first.
add_second_fit_source <- function(dt_metrics, src_name = "alt", factors = SECOND_SOURCE_FACTORS) {
  checkmate::assert_data_table(dt_metrics)
  checkmate::assert_numeric(factors, any.missing = FALSE, min.len = 1, names = "unique")
  checkmate::assert_names(names(dt_metrics), must.include = c("fit_source", names(factors)))
  checkmate::assert_string(src_name)
  checkmate::assert_false(src_name %in% dt_metrics[["fit_source"]])
  second <- data.table::copy(dt_metrics)
  data.table::set(second, j = "fit_source", value = src_name)
  for (col in names(factors)) {
    data.table::set(second, j = col, value = second[[col]] * factors[[col]])
  }
  rbind(dt_metrics, second)
}

# The data of the layers of a plot, as they are drawn.
# Arguments: plt, a ggplot object; geom, NULL for every layer, or a character vector of the classes of
#   the geoms to keep (for example "GeomPoint" for the points and "GeomLine" for the curves).
# Returns: a list with one data.table per layer, in the order of the layers.
get_layer_data <- function(plt, geom = NULL) {
  checkmate::assert_class(plt, "ggplot")
  checkmate::assert_character(geom, any.missing = FALSE, min.len = 1, null.ok = TRUE)
  built <- ggplot2::ggplot_build(plt)
  layer_data <- lapply(built$data, data.table::as.data.table)
  if (!is.null(geom)) {
    layer_geom <- vapply(built$plot$layers, function(layer) class(layer$geom)[1], character(1))
    layer_data <- layer_data[layer_geom %in% geom]
  }
  layer_data
}

# The label that the registry of the experiment types declares for a normalization type.
# The tests of the labels read the label of a built-in experiment type here, not from a string typed in the
# test: the registry is the contract, and a version of gDRutils can declare other labels or other ids.
# Arguments: experiment_type, string with the name or the key of an experiment type;
#   normalization_type, string with the id of the normalization;
#   fallback, string returned when the type does not declare the id (the id itself by default).
# Returns: the string label.
registry_label <- function(experiment_type, normalization_type, fallback = normalization_type) {
  checkmate::assert_string(experiment_type)
  checkmate::assert_string(normalization_type)
  checkmate::assert_string(fallback)
  declared <- gDRutils::get_experiment_type(experiment_type)[["normalizations"]]
  ids <- vapply(declared, function(entry) as.character(entry[["id"]])[1L], character(1))
  hit <- match(normalization_type, ids)
  if (is.na(hit)) {
    fallback
  } else {
    declared[[hit]][["label"]]
  }
}

# The names of the experiment types of the tests, as gDRutils declares them.
sa_name <- gDRutils::get_supported_experiments("sa")
combo_name <- gDRutils::get_supported_experiments("combo")
time_course_name <- gDRutils::get_supported_experiments("time-course")
# the short keys of the same types, which the registry accepts in place of the names
sa_key <- gDRutils::get_experiment_type(sa_name)[["key"]]
combo_key <- gDRutils::get_experiment_type(combo_name)[["key"]]

# The tests that are not about the warning for a table without unit columns start with the warning given
# already, so that the first plot of the run does not carry it. local_units_warning_reset() gives it back to
# the test that checks it, for the length of the test.
.units_state$assumed_warned <- TRUE
local_units_warning_reset <- function(env = parent.frame()) {
  .units_state$assumed_warned <- FALSE
  withr::defer(.units_state$assumed_warned <- TRUE, envir = env)
}

# The identifiers of the drugs of an object, in both drug slots.
# Arguments: se, a SummarizedExperiment.
# Returns: the character vector of the distinct drug identifiers.
get_drug_ids <- function(se) {
  checkmate::assert_class(se, "SummarizedExperiment")
  row_data <- SummarizedExperiment::rowData(se)
  slots <- intersect(c("Gnumber", "Gnumber_2"), names(row_data))
  unique(as.character(unlist(lapply(slots, function(slot) row_data[[slot]]))))
}

# The converted tables of an object whose drugs have a stored unit, with the unit columns.
# The unit of every drug is stored with the object, so that no unit is assumed and no warning is given.
# Arguments: se, a SummarizedExperiment; assays, the names of the assays to convert;
#   unit, string with the unit of the drugs that `by_drug` does not name;
#   by_drug, named character vector with the unit of some drugs (the names are the drug identifiers).
# Returns: a list of data.tables, named by the assays.
get_unit_tables <- function(se, assays, unit = "uM", by_drug = NULL) {
  checkmate::assert_class(se, "SummarizedExperiment")
  checkmate::assert_character(assays, any.missing = FALSE, min.len = 1)
  checkmate::assert_string(unit)
  checkmate::assert_character(by_drug, any.missing = FALSE, names = "unique", null.ok = TRUE)
  ids <- get_drug_ids(se)
  checkmate::assert_subset(names(by_drug), ids)
  units <- stats::setNames(rep(unit, length(ids)), ids)
  units[names(by_drug)] <- by_drug
  se <- gDRutils::set_drug_units(se, units)
  stats::setNames(lapply(assays, function(assay) {
    gDRutils::convert_se_assay_to_dt(se, assay, include_units = TRUE)
  }), assays)
}

# A table without its unit columns, as a table made without `include_units`.
# Arguments: dt, a data.table with unit columns.
# Returns: the data.table without the columns whose name ends with `_unit` or `_unit_source`.
drop_unit_columns <- function(dt) {
  checkmate::assert_data_table(dt)
  out <- data.table::copy(dt)
  unit_cols <- grep("_unit(_source)?$", names(out), value = TRUE)
  out[, (unit_cols) := NULL]
  out[]
}

# The label of a concentration axis as a plot has it: the name and the units that gDRutils writes.
# Arguments: name, string; units, character vector of units.
# Returns: the string "<name> [<units>]".
unit_label <- function(name, units) {
  checkmate::assert_string(name)
  checkmate::assert_character(units, min.len = 1)
  sprintf("%s [%s]", name, toString(gDRutils::format_unit(units)))
}

# The first warning that an expression gives.
# Arguments: expr, an expression.
# Returns: the condition of the first warning, or NULL when the expression gives none.
get_first_warning <- function(expr) {
  tryCatch({
    expr
    NULL
  }, warning = function(w) w)
}
