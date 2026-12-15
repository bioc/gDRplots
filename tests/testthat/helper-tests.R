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
  if (is.na(hit)) fallback else declared[[hit]][["label"]]
}
