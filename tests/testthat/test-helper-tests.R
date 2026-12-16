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
  expect_error(registry_label(sa_name, c("RV", "GR")), "normalization_type")
})

test_that("get_drug_ids returns the drugs of both slots", {
  se_sa <- gDRutils::get_synthetic_data("small")[[sa_name]]
  expect_identical(get_drug_ids(se_sa), unique(as.character(SummarizedExperiment::rowData(se_sa)[["Gnumber"]])))
  expect_true(all(c("G00002", "G00011") %in% get_drug_ids(se_sa)))

  se_combo <- gDRutils::get_synthetic_data("combo_2dose_nonoise")[[combo_name]]
  expect_setequal(get_drug_ids(se_combo), c("G00002", "G00003", "G00004", "G00026"))
  expect_error(get_drug_ids("se"), "Assertion on 'se' failed")
})

test_that("get_unit_tables converts the assays of an object with the stored units of all drugs", {
  se <- gDRutils::get_synthetic_data("small")[[sa_name]]
  res <- get_unit_tables(se, c("Metrics", "Averaged"), unit = "pM", by_drug = c(G00002 = "nM"))
  expect_named(res, c("Metrics", "Averaged"))
  expect_true(all(vapply(res, data.table::is.data.table, logical(1))))
  units <- unique(res$Metrics[, c("Gnumber", "Concentration_unit", "Concentration_unit_source")])
  expect_identical(units[Gnumber == "G00002"][["Concentration_unit"]], "nM")
  expect_identical(units[Gnumber == "G00003"][["Concentration_unit"]], "pM")
  expect_setequal(units[["Concentration_unit_source"]], "declared")
  # every drug has a record, so no unit is assumed
  expect_warning(get_unit_tables(se, "Metrics"), NA)

  expect_error(get_unit_tables(se, "Metrics", by_drug = c(G99999 = "nM")), "subset")
  expect_error(get_unit_tables(se, "Metrics", by_drug = c("nM")), "names")
  expect_error(get_unit_tables(se, character(0)), "assays")
})

test_that("drop_unit_columns removes the unit columns and nothing else", {
  dt <- data.table::data.table(a = 1, Concentration_unit = "nM", Concentration_unit_source = "declared",
                               Concentration_2_unit = "uM", Concentration_2_unit_source = "read", unit_of_b = 2)
  expect_identical(names(drop_unit_columns(dt)), c("a", "unit_of_b"))
  expect_identical(names(dt), c("a", "Concentration_unit", "Concentration_unit_source", "Concentration_2_unit",
                                "Concentration_2_unit_source", "unit_of_b"))
  expect_identical(names(drop_unit_columns(data.table::data.table(a = 1))), "a")
  expect_error(drop_unit_columns(list()), "Assertion on 'dt' failed")
})

test_that("unit_label and get_first_warning give the label of a unit and the first warning", {
  expect_identical(unit_label("drug", "nM"), "drug [nM]")
  expect_identical(unit_label("drug", c("nM", "uM")), "drug [nM, \U00B5M]")
  expect_error(unit_label(1, "nM"), "Assertion on 'name' failed")

  expect_null(get_first_warning(1 + 1))
  cnd <- get_first_warning({
    warning("first")
    warning("second")
  })
  expect_identical(conditionMessage(cnd), "first")
})

test_that("local_units_warning_reset gives back the warning for the length of a test", {
  expect_true(.units_state$assumed_warned)
  local({
    local_units_warning_reset()
    expect_false(.units_state$assumed_warned)
  })
  expect_true(.units_state$assumed_warned)
})
