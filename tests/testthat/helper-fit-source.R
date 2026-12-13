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
