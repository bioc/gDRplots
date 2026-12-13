# Helpers of the tests that need a second fit source in a table of fits.

# Metrics table with a second fit source: the rows of the table are copied under `src_name`, with
# other curve parameters and fit statistics so that the curves and the statistics of the two sources differ.
add_second_fit_source <- function(dt_metrics, src_name = "alt") {
  second <- data.table::copy(dt_metrics)
  second[, `:=`(fit_source = src_name, ec50 = ec50 * 10, r2 = r2 / 2, rss = rss * 2)]
  rbind(dt_metrics, second)
}

# The data of every layer of a plot, as it is drawn.
get_layer_data <- function(plt) {
  lapply(ggplot2::ggplot_build(plt)$data, data.table::as.data.table)
}

# The warnings of class `gDRplots_fit_source_not_found` raised by `expr`. An error of `expr` is ignored
# and other warnings are muffled, so that a call can be checked for what it says about the fit source.
fit_source_warnings <- function(expr) {
  found <- list()
  withCallingHandlers(
    try(expr, silent = TRUE),
    warning = function(w) {
      if (inherits(w, "gDRplots_fit_source_not_found")) found[[length(found) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  found
}

# `expr` raises exactly one warning for the fit source "no_such_source" and names the sources of the data.
expect_no_such_fit_source <- function(expr, sources = "gDR") {
  warns <- fit_source_warnings(expr)
  testthat::expect_length(warns, 1L)
  if (length(warns) == 1L) {
    testthat::expect_match(conditionMessage(warns[[1L]]), "fit_source 'no_such_source'", fixed = TRUE)
    testthat::expect_match(conditionMessage(warns[[1L]]),
                           paste0("are: ", toString(sprintf("'%s'", sources))), fixed = TRUE)
  }
}
