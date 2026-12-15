test_that("add_second_fit_source adds a source that differs by the named factors", {
  dt <- data.table::data.table(fit_source = c("gDR", "gDR"), ec50 = c(1, 2), r2 = c(0.8, 0.9),
                               rss = c(0.1, 0.2), x_mean = c(0.5, 0.6), other = c("a", "b"))
  res <- add_second_fit_source(dt)

  expect_identical(res[["fit_source"]], c("gDR", "gDR", "alt", "alt"))
  expect_equal(res[fit_source == "gDR"], dt)
  second <- res[fit_source == "alt"]
  expect_named(SECOND_SOURCE_FACTORS, c("ec50", "r2", "rss"))
  for (col in names(SECOND_SOURCE_FACTORS)) {
    expect_equal(second[[col]], dt[[col]] * SECOND_SOURCE_FACTORS[[col]])
    expect_false(isTRUE(all.equal(second[[col]], dt[[col]])))
  }
  expect_equal(second[["x_mean"]], dt[["x_mean"]])
  expect_identical(second[["other"]], dt[["other"]])
  expect_identical(add_second_fit_source(dt, "other_fit")[["fit_source"]][3], "other_fit")

  # the factors can be chosen, and the columns that they do not name stay as they are
  res <- add_second_fit_source(dt, factors = c(x_mean = 3))
  expect_equal(res[fit_source == "alt", x_mean], dt[["x_mean"]] * 3)
  expect_equal(res[fit_source == "alt", ec50], dt[["ec50"]])

  # the input is not changed, and wrong inputs fail with a message
  expect_identical(dt[["fit_source"]], c("gDR", "gDR"))
  expect_error(add_second_fit_source(as.list(dt)), "Assertion on 'dt_metrics' failed")
  expect_error(add_second_fit_source(dt[, !"rss"]), "Names must include")
  expect_error(add_second_fit_source(dt, 1), "Assertion on 'src_name' failed")
  expect_error(add_second_fit_source(dt, "gDR"), "src_name %in% dt_metrics")
  expect_error(add_second_fit_source(dt, factors = c(2, 3)), "Assertion on 'factors' failed")
  expect_error(add_second_fit_source(dt, factors = c(no_such_column = 2)), "Names must include")
})

test_that("get_layer_data returns the data of each layer, or of the layers of some geoms", {
  plt <- ggplot2::ggplot(data.frame(x = 1:3, y = c(2, 4, 3)), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    ggplot2::geom_line() +
    ggplot2::geom_hline(yintercept = 1)

  layers <- get_layer_data(plt)
  expect_length(layers, length(plt$layers))
  expect_true(all(vapply(layers, data.table::is.data.table, logical(1))))
  expect_equal(layers[[1]][["y"]], c(2, 4, 3))
  expect_equal(layers[[3]][["yintercept"]], 1)

  expect_length(get_layer_data(plt, "GeomPoint"), 1L)
  expect_equal(get_layer_data(plt, "GeomPoint")[[1]], layers[[1]])
  expect_equal(get_layer_data(plt, c("GeomPoint", "GeomLine")), layers[1:2])
  expect_length(get_layer_data(plt, "GeomText"), 0L)

  expect_error(get_layer_data("plot"), "Assertion on 'plt' failed")
  expect_error(get_layer_data(plt, 1), "Assertion on 'geom' failed")
})

test_that("registry_label reads the label of a normalization from the registry of the experiment types", {
  gDRutils::with_experiment_types({
    gDRutils::register_fit_profile("gdrplots-test-helper", slicing_cols = "normalization_type",
                                   slicing_values = "EI", input_assay = "Averaged")
    gDRutils::register_experiment_type(
      name = "gdrplots-test-helper", key = "gdrplotshelper", nested_roles = "concentration",
      assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
      fit_profiles = "gdrplots-test-helper",
      normalizations = list(list(id = "EI", label = "Enzyme inhibition", description = "Test",
                                 requires = character(0), direction = "higher_is_stronger", unit = "percent"))
    )
    expect_identical(registry_label("gdrplots-test-helper", "EI"), "Enzyme inhibition")
    expect_identical(registry_label("gdrplotshelper", "EI"), "Enzyme inhibition")
    # an id that the type does not declare: the id, or the fallback
    expect_identical(registry_label("gdrplots-test-helper", "RV"), "RV")
    expect_identical(registry_label("gdrplots-test-helper", "RV", "other"), "other")
  })
  expect_error(registry_label("no-such-type", "RV"))
  expect_error(registry_label("single-agent", c("RV", "GR")), "normalization_type")
})
