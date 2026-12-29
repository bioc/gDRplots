context("Test labels of the concentration and the response axes")

micro_m <- "\U00B5M"
# drawn rows with the unit columns of two drug slots
dt_units <- data.table::data.table(
  DrugName = c("A", "A", "B", "B"),
  Gnumber = c("G1", "G1", "G2", "G2"),
  CellLineName = c("CL1", "CL2", "CL1", "CL2"),
  Concentration_unit = c("nM", "nM", "uM", "uM"),
  Concentration_2_unit = c("pM", "pM", "pM", "pM")
)
both_slots <- c("concentration", "concentration2")

test_that(".get_axis_units reads the unit of the drawn rows in the canonical spelling", {
  expect_identical(.get_axis_units(dt_units[DrugName == "A"]), "nM")
  expect_identical(.get_axis_units(dt_units[DrugName == "B"]), "uM")
  expect_identical(.get_axis_units(dt_units[DrugName == "A"], roles = "concentration2"), "pM")

  # the spellings are one unit, written as gDRutils writes it; the units are listed once, in alphabetical
  # order, whatever the order of the rows
  spelled <- data.table::data.table(curve = 1:5, Concentration_unit = c(micro_m, "UM", "NM", "\U03BCM", "nM"))
  expect_identical(.get_axis_units(spelled, by = "curve"), c("nM", "uM"))
  expect_identical(.get_axis_units(spelled[c(1, 2, 4)]), "uM")
  expect_identical(.get_axis_units(data.table::data.table(curve = 1:3, Concentration_unit = c("uM", "nM", "mg/ml")),
                                   by = "curve"),
                   c("mg/mL", "nM", "uM"))
  expect_identical(.get_axis_units(dt_units[c(4, 1)], by = "DrugName"), c("nM", "uM"))

  # a table, or a list of tables; NULL stands for a table that is not drawn
  expect_identical(.get_axis_units(list(dt_units[DrugName == "A"], dt_units[DrugName == "B"]), by = "DrugName"),
                   c("nM", "uM"))
  expect_identical(.get_axis_units(list(NULL, dt_units[DrugName == "B"])), "uM")

  expect_error(.get_axis_units(list(dt_units, "table")), "dt_drawn")
  expect_error(.get_axis_units(dt_units, roles = "concentration4"), "roles")
  expect_error(.get_axis_units(dt_units, by = 1), "by")
})

test_that(".get_axis_units gives the default unit when no row has a unit", {
  default_unit <- gDRutils::get_default_concentration_unit()
  expect_warning({
    expect_identical(.get_axis_units(NULL), default_unit)
    expect_identical(.get_axis_units(list(NULL, NULL)), default_unit)
    expect_identical(.get_axis_units(list()), default_unit)
    # a table without rows, or with rows without a drug in the slot (no unit)
    expect_identical(.get_axis_units(dt_units[0]), default_unit)
    expect_identical(.get_axis_units(data.table::data.table(Concentration_unit = c(NA_character_, NA_character_))),
                     default_unit)
    expect_identical(.get_axis_units(dt_units[0], roles = "concentration2"), default_unit)
  }, NA)
  # a row without a drug does not hide the unit of the others
  expect_identical(.get_axis_units(data.table::data.table(Concentration_unit = c(NA_character_, "nM"))), "nM")
})

test_that(".get_axis_units finds the unit columns under the concentration identifiers that are active", {
  # the unit columns are named after the concentration identifiers of the object that the table comes from
  # (gDRutils::get_unit_columns() names them for the identifiers that are active)
  dt_dose <- data.table::copy(dt_units)
  data.table::setnames(dt_dose, c("Concentration_unit", "Concentration_2_unit"), c("Dose_unit", "Dose_2_unit"))
  gDRutils::with_identifiers(list(concentration = "Dose", concentration2 = "Dose_2"), {
    expect_warning({
      expect_identical(.get_axis_units(dt_dose[DrugName == "A"]), "nM")
      expect_identical(.get_axis_units(dt_dose[DrugName == "A"], roles = "concentration2"), "pM")
      expect_identical(.get_axis_units(dt_dose, by = "DrugName"), c("nM", "uM"))
    }, NA)
  })

  # under the default identifiers the table has no unit column: the unit is assumed, and the warning names
  # the column that is looked for
  local_units_warning_reset()
  cnd <- get_first_warning(.get_axis_units(dt_dose))
  expect_true(inherits(cnd, "gDRplots_units_assumed"))
  expect_match(conditionMessage(cnd), "Concentration_unit", fixed = TRUE)
})

test_that(".get_axis_units lists the units of the curves, each curve having one unit", {
  # different curves with different units: each unit once
  expect_identical(.get_axis_units(dt_units, by = "DrugName"), c("nM", "uM"))
  expect_identical(.get_axis_units(dt_units, by = c("DrugName", "CellLineName")), c("nM", "uM"))

  # one curve with two units is an error that names the curve
  dt_mixed <- data.table::copy(dt_units)
  dt_mixed[2, Concentration_unit := "uM"]
  expect_error(.get_axis_units(dt_mixed, by = "DrugName"), "'A' \\(nM, uM\\)")
  expect_error(.get_axis_units(dt_mixed, by = "DrugName"), "convert_concentration")
  # without groups, all rows are one group
  expect_error(.get_axis_units(dt_units), "'all rows' \\(nM, uM\\)")
  # the groups are the combinations of the columns
  expect_identical(.get_axis_units(dt_mixed, by = c("DrugName", "CellLineName")), c("nM", "uM"))
  expect_error(.get_axis_units(dt_units, by = "no_such_column"), "no_such_column")
})

test_that(".get_axis_units needs one unit for an axis of the sum of two concentrations", {
  drug_a <- dt_units[DrugName == "A"]
  expect_error(.get_axis_units(drug_a, roles = both_slots, by = "DrugName"), "'A' \\(nM, pM\\)")
  expect_error(.get_axis_units(drug_a, roles = both_slots), "'all rows' \\(nM, pM\\)")

  same <- data.table::copy(dt_units)
  same[, Concentration_2_unit := Concentration_unit]
  expect_identical(.get_axis_units(same, roles = both_slots, by = "DrugName"), c("nM", "uM"))
  expect_identical(.get_axis_units(same[DrugName == "A"], roles = both_slots, by = "DrugName"), "nM")
  # the second slot is empty (a single agent among the rows): its missing unit gives no unit
  single <- data.table::copy(drug_a)
  single[, Concentration_2_unit := NA_character_]
  expect_identical(.get_axis_units(single, roles = both_slots, by = "DrugName"), "nM")
})

test_that(".get_axis_units resolves a name shared by two identifiers by the unit of each row", {
  # the drug name A is on G1 (nM) and on G9 (uM)
  dt_shared <- data.table::rbindlist(list(
    dt_units[DrugName == "A"],
    data.table::data.table(DrugName = "A", Gnumber = "G9", CellLineName = "CL3",
                           Concentration_unit = "uM", Concentration_2_unit = "pM")
  ))
  # the curves are told apart by the identifier, or by the cell line: each has its unit
  expect_identical(.get_axis_units(dt_shared, by = "Gnumber"), c("nM", "uM"))
  expect_identical(.get_axis_units(dt_shared, by = "CellLineName"), c("nM", "uM"))
  # the result does not depend on the order of the rows
  expect_identical(.get_axis_units(dt_shared[3:1], by = "Gnumber"), c("nM", "uM"))
  expect_identical(.get_axis_units(dt_shared[3:1], by = "CellLineName"), c("nM", "uM"))
  # the curve of the name has two units
  expect_error(.get_axis_units(dt_shared, by = "DrugName"), "'A' \\(nM, uM\\)")
  # a row without identifier has its own unit
  dt_na_id <- data.table::copy(dt_shared)
  dt_na_id[3, Gnumber := NA_character_]
  expect_identical(.get_axis_units(dt_na_id, by = "CellLineName"), c("nM", "uM"))
  expect_identical(.get_axis_units(dt_na_id, by = "Gnumber"), c("nM", "uM"))
})

test_that(".get_axis_units refuses a unit that is not known", {
  expect_error(.get_axis_units(data.table::data.table(Concentration_unit = c("nM", "furlong"))),
               "unknown concentration unit")
})

test_that(".get_axis_units gives the error of mixed units the class gDRplots_mixed_units", {
  dt_mixed <- data.table::copy(dt_units)
  dt_mixed[2, Concentration_unit := "uM"]
  # one curve with two units, with and without groups, and one axis of the sum of two concentrations
  expect_error(.get_axis_units(dt_mixed, by = "DrugName"), class = "gDRplots_mixed_units")
  expect_error(.get_axis_units(dt_units), class = "gDRplots_mixed_units")
  expect_error(.get_axis_units(dt_units[DrugName == "A"], roles = both_slots, by = "DrugName"),
               class = "gDRplots_mixed_units")

  # the class has the usual parents, and the message and the empty call are those of a plain error
  cnd <- tryCatch(.get_axis_units(dt_mixed, by = "DrugName"), error = function(e) e)
  expect_identical(class(cnd), c("gDRplots_mixed_units", "error", "condition"))
  expect_null(conditionCall(cnd))
  msg <- conditionMessage(cnd)
  expect_match(msg, "^the concentrations drawn along one curve or one axis are in more than one unit: ")
  expect_match(msg, "'A' \\(nM, uM\\)\\. Convert them to one unit with gDRutils::convert_concentration\\(\\)")

  # a handler of the class catches this error and no other one
  handle <- function(expr) tryCatch(expr, gDRplots_mixed_units = function(e) "mixed")
  expect_identical(handle(.get_axis_units(dt_mixed, by = "DrugName")), "mixed")
  expect_error(handle(.get_axis_units(data.table::data.table(Concentration_unit = c("nM", "furlong")))),
               "unknown concentration unit")
  expect_error(handle(.get_axis_units(dt_units, by = "no_such_column")), "no_such_column")
  expect_error(handle(.get_axis_units(dt_units, roles = "concentration4")), "roles")
  # one unit for each curve is no error
  expect_identical(handle(.get_axis_units(dt_units, by = "DrugName")), c("nM", "uM"))
})

test_that(".get_axis_units warns once per session about a table without unit columns", {
  local_units_warning_reset()
  default_unit <- gDRutils::get_default_concentration_unit()
  no_units <- drop_unit_columns(dt_units)

  expect_true(inherits(get_first_warning(.get_axis_units(no_units)), "gDRplots_units_assumed"))
  expect_true(.units_state$assumed_warned)
  # the second call gives no warning, and the same unit
  expect_warning(res <- .get_axis_units(no_units), NA)
  expect_identical(res, default_unit)

  # the warning is of the classes of the assumed units, and names the column and the way to have it
  .units_state$assumed_warned <- FALSE
  cnd <- get_first_warning(.get_axis_units(no_units))
  expect_s3_class(cnd, c("gDRplots_units_assumed", "gDR_units_assumed", "warning", "condition"), exact = TRUE)
  expect_match(conditionMessage(cnd), "Concentration_unit", fixed = TRUE)
  expect_match(conditionMessage(cnd), "include_units = TRUE", fixed = TRUE)
  expect_match(conditionMessage(cnd), "once per R session", fixed = TRUE)

  # the table has the unit columns of the first slot and not of the second
  .units_state$assumed_warned <- FALSE
  cnd <- get_first_warning(.get_axis_units(dt_units[, !"Concentration_2_unit"], roles = "concentration2"))
  expect_match(conditionMessage(cnd), "Concentration_2_unit", fixed = TRUE)
  expect_identical(suppressWarnings(.get_axis_units(dt_units[, !"Concentration_2_unit"], roles = "concentration2")),
                   default_unit)
  # with the columns, no warning is given and the warning stays to be given
  .units_state$assumed_warned <- FALSE
  expect_warning(.get_axis_units(dt_units, by = "DrugName"), NA)
  expect_false(.units_state$assumed_warned)

  # one table without the columns among tables that have them: the unit is assumed
  cnd <- get_first_warning(.get_axis_units(list(dt_units, no_units)))
  expect_true(inherits(cnd, "gDRplots_units_assumed"))
  expect_identical(suppressWarnings(.get_axis_units(list(dt_units, no_units))), default_unit)
})

test_that(".get_conc_axis_label writes the name and the units, with the micro sign", {
  expect_identical(.get_conc_axis_label("Concentration", "uM"), paste0("Concentration [", micro_m, "]"))
  expect_identical(.get_conc_axis_label("Concentration", "nM"), "Concentration [nM]")
  expect_identical(.get_conc_axis_label("drug_001", c("nM", "uM")), paste0("drug_001 [nM, ", micro_m, "]"))
  # only the units that gDRutils knows with a micro prefix change
  expect_identical(.get_conc_axis_label("drug", "ug/mL"), "drug [\U00B5g/mL]")
  expect_identical(.get_conc_axis_label("drug", c("mg/mL", "ng/mL")), "drug [mg/mL, ng/mL]")
  expect_identical(.get_conc_axis_label("a [b]", "pM"), "a [b] [pM]")
  # the label is the text of gDRutils
  expect_identical(.get_conc_axis_label("x", "uM"), unit_label("x", "uM"))

  expect_error(.get_conc_axis_label(1, "nM"), "name")
  expect_error(.get_conc_axis_label("a", character(0)), "units")
  expect_error(.get_conc_axis_label("a", NA_character_), "units")
})

test_that(".get_conc_axis_ticks covers 1e-5 to 100 and adds the decades that the data reach", {
  usual <- .get_conc_axis_ticks(c(-3.5, 2.5))
  expect_equal(usual$breaks, -5:2)
  expect_identical(usual$labels, c("1e-5", "1e-4", "0.001", "0.01", "0.1", "1", "10", "100"))

  # data in nanomolar reach 10000
  nano <- .get_conc_axis_ticks(c(-0.5, 4.5))
  expect_equal(nano$breaks, -5:4)
  expect_identical(nano$labels[1:8], usual$labels)
  expect_identical(nano$labels[9:10], c("1e3", "1e4"))

  # and picomolar data go below 1e-5; the powers of ten have one scheme in both directions
  pico <- .get_conc_axis_ticks(c(-7.5, 0.5))
  expect_equal(pico$breaks, -7:2)
  expect_identical(pico$labels[1:3], c("1e-7", "1e-6", "1e-5"))
})

test_that(".get_conc_axis_ticks keeps the number of ticks and refuses a range that is not finite", {
  wide <- .get_conc_axis_ticks(c(-300, 300))
  expect_lte(length(wide$breaks), 15L)
  expect_length(wide$labels, length(wide$breaks))
  expect_true(all(diff(wide$breaks) > 0))
  expect_lte(length(.get_conc_axis_ticks(c(-300, 300), max_ticks = 5L)$breaks), 5L)
  expect_length(.get_conc_axis_ticks(c(-5, 9))$breaks, 15L)

  expect_error(.get_conc_axis_ticks(c(-Inf, 2)), "view")
  expect_error(.get_conc_axis_ticks(c(0, NaN)), "view")
  expect_error(.get_conc_axis_ticks(c(NA_real_, 1)), "view")
  expect_error(.get_conc_axis_ticks(c(-1, 1, 2)), "view")
  expect_error(.get_conc_axis_ticks(c(-1, 1), max_ticks = 1), "max_ticks")
})

test_that(".get_conc_axis_ticks ends on the last decade when it thins the ticks", {
  # 8 decades in 3 ticks: every third decade, counted back from 100
  thin <- .get_conc_axis_ticks(c(-5, 2), max_ticks = 3L)
  expect_equal(thin$breaks, c(-4, -1, 2))
  expect_identical(thin$labels, c("1e-4", "0.1", "100"))

  # other strides and ranges, the last decade being the last one of the range
  expect_equal(.get_conc_axis_ticks(c(-5, 2), max_ticks = 4L)$breaks, c(-4, -2, 0, 2))
  expect_equal(.get_conc_axis_ticks(c(-5, 2), max_ticks = 2L)$breaks, c(-2, 2))
  expect_equal(.get_conc_axis_ticks(c(-5, 4), max_ticks = 4L)$breaks, c(-5, -2, 1, 4))
  expect_equal(.get_conc_axis_ticks(c(-7.5, 5.5), max_ticks = 5L)$breaks, c(-7, -4, -1, 2, 5))

  # a wide range ends on the last decade, with an even stride and not more ticks than allowed
  wide <- .get_conc_axis_ticks(c(-300, 300))
  expect_equal(max(wide$breaks), 300)
  expect_lte(length(wide$breaks), 15L)
  expect_length(unique(diff(wide$breaks)), 1L)
  narrow <- .get_conc_axis_ticks(c(-300, 300), max_ticks = 5L)
  expect_equal(max(narrow$breaks), 300)
  expect_lte(length(narrow$breaks), 5L)

  # no thinning, no change: all the decades from the first to the last
  expect_equal(.get_conc_axis_ticks(c(-5, 2), max_ticks = 8L)$breaks, -5:2)
  expect_equal(.get_conc_axis_ticks(c(-5, 9))$breaks, -5:9)
  expect_equal(.get_conc_axis_ticks(c(-0.5, 4.5), max_ticks = 10L)$breaks, -5:4)
})

test_that(".get_normalization_label reads the label of the experiment type, and falls back", {
  expect_identical(.get_normalization_label("GR"), "GR")
  expect_identical(.get_normalization_label("RV", NULL), "RV")
  expect_identical(.get_normalization_label("RV", NULL, fallback = "Relative Viability"), "Relative Viability")

  # the labels of the built-in types, by name and by key, are the ones that the registry declares (the
  # registry is the contract, not a string: gDRutils can declare other labels, or other ids for a type)
  expect_identical(.get_normalization_label("RV", sa_name), registry_label(sa_name, "RV"))
  expect_identical(.get_normalization_label("GR", sa_name), registry_label(sa_name, "GR"))
  expect_identical(.get_normalization_label("GR", sa_key), registry_label(sa_name, "GR"))
  expect_identical(.get_normalization_label("GR", combo_name), registry_label(combo_name, "GR"))
  expect_identical(.get_normalization_label("RV", time_course_name), registry_label(time_course_name, "RV"))
  expect_identical(.get_normalization_label("GR", time_course_name), registry_label(time_course_name, "GR"))
  # an id that a type does not declare keeps the id, or the fallback, whichever ids the registry declares
  expect_identical(.get_normalization_label("NGR", sa_name), registry_label(sa_name, "NGR"))
  expect_identical(.get_normalization_label("NGR", sa_name, fallback = "x"), registry_label(sa_name, "NGR", "x"))

  expect_error(.get_normalization_label(1), "normalization_type")
  expect_error(.get_normalization_label("GR", 1), "experiment_type")
  expect_error(.get_normalization_label("GR", fallback = NA_character_), "fallback")
})

test_that(".get_normalization_label warns for a type that is not registered, and hides no other error", {
  expect_warning(res <- .get_normalization_label("GR", "no-such-type"), "'no-such-type' is not registered")
  expect_identical(res, "GR")
  expect_warning(res <- .get_normalization_label("GR", "no-such-type", fallback = "x"), "not registered")
  expect_identical(res, "x")
  # a mistyped name is not taken for a registered one
  expect_warning(.get_normalization_label("GR", "single-agnt"), "not registered")

  # an error of the registry is not turned into a label
  mockery::stub(
    where = .get_normalization_label,
    what = "gDRutils::get_experiment_type",
    how = function(...) stop("the registry failed"),
    depth = 1
  )
  expect_error(.get_normalization_label("GR", sa_name), "the registry failed")
})

test_that(".get_normalization_label reads the label of a registered type", {
  gDRutils::with_experiment_types({
    gDRutils::register_fit_profile("gdrplots-test-ei", slicing_cols = "normalization_type",
                                   slicing_values = "EI", input_assay = "Averaged")
    gDRutils::register_experiment_type(
      name = "gdrplots-test-ei", key = "gdrplotsei", nested_roles = "concentration",
      assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
      fit_profiles = "gdrplots-test-ei",
      normalizations = list(list(id = "EI", label = "Enzyme inhibition (percent)", description = "Test",
                                 requires = character(0), direction = "higher_is_stronger", unit = "percent"))
    )
    expect_identical(.get_normalization_label("EI", "gdrplots-test-ei"), "Enzyme inhibition (percent)")
    expect_identical(.get_normalization_label("EI", "gdrplotsei"), "Enzyme inhibition (percent)")
    expect_identical(.get_normalization_label("RV", "gdrplots-test-ei"), "RV")
  })
  # the type is gone with the registration
  expect_warning(res <- .get_normalization_label("EI", "gdrplots-test-ei"), "not registered")
  expect_identical(res, "EI")
})

test_that(".get_normalization_label falls back for the ids that a type does not declare", {
  gDRutils::with_experiment_types({
    gDRutils::register_fit_profile("gdrplots-test-part", slicing_cols = "normalization_type",
                                   slicing_values = c("RV", "NGR"), input_assay = "Averaged")
    gDRutils::register_experiment_type(
      name = "gdrplots-test-part", key = "gdrplotspart", nested_roles = "concentration",
      assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
      fit_profiles = "gdrplots-test-part",
      normalizations = list(
        list(id = "RV", label = "Viability (relative)", description = "Test", requires = character(0),
             direction = "lower_is_stronger", unit = "dimensionless"),
        list(id = "NGR", label = "Normalized growth rate", description = "Test", requires = character(0),
             direction = "lower_is_stronger", unit = "dimensionless")
      )
    )
    expect_identical(.get_normalization_label("RV", "gdrplots-test-part"), "Viability (relative)")
    expect_identical(.get_normalization_label("NGR", "gdrplots-test-part"), "Normalized growth rate")
    # GR is not declared: the id, or the title that the caller gives
    expect_identical(.get_normalization_label("GR", "gdrplots-test-part"), "GR")
    expect_identical(.get_normalization_label("GR", "gdrplots-test-part", fallback = "GR Value"), "GR Value")
  })
})

test_that("the titles of the normalization types of a report are the ones that the report shows", {
  expect_identical(.NORMALIZATION_TITLES, c(RV = "Relative Viability", GR = "GR Value"))
})


test_that(".get_metric_label takes the label the record declares, and otherwise the label of the plots", {
  expect_identical(.get_metric_label("xc50", "GR"), get_hm_title("xc50", "GR"))
  expect_identical(.get_metric_label("x_max", "RV"), get_hm_title("x_max", "RV"))
  # a type given by name takes the label of its record; NULL keeps the label of the plots
  sa_metrics <- gDRutils::get_experiment_type("single-agent")[["metrics"]]
  sa_x_max <- Filter(function(entry) identical(entry[["name"]], "x_max"), sa_metrics)[[1]]
  expect_identical(.get_metric_label("x_max", "RV", gDRutils::get_supported_experiments("sa")),
                   sa_x_max[["label"]])
  gDRutils::with_experiment_types({
    gDRutils::register_fit_profile("label-test", slicing_cols = "normalization_type",
                                   slicing_values = c("A", "B"), input_assay = "Averaged")
    gDRutils::register_experiment_type(
      name = "label-test", key = "lt", nested_roles = "concentration",
      assays = list(averaged = "Averaged", metrics = "Metrics"), fit_profiles = "label-test",
      normalizations = list(list(id = "A", label = "A value"), list(id = "B", label = "B value")),
      metrics = list(list(name = "ec50", label = "Half-maximal dose", better = "lower"),
                     list(name = "x_max", label = "Largest effect of B", normalizations = "B"),
                     list(name = "xc50", label = "Crossing dose"))
    )
    expect_identical(.get_metric_label("ec50", "A", "label-test"), "Half-maximal dose")
    expect_identical(.get_metric_label("ec50", "B", "lt"), "Half-maximal dose")
    expect_identical(.get_metric_label("x_max", "B", "label-test"), "Largest effect of B")
    # an entry for other normalizations, and a metric the record does not declare, give the fallback
    expect_identical(.get_metric_label("x_max", "A", "label-test"),
                     gDRutils::prettify_flat_metrics("x_max_A", human_readable = TRUE))
    expect_identical(.get_metric_label("h", "A", "label-test"),
                     gDRutils::prettify_flat_metrics("h_A", human_readable = TRUE))
    # xc50 is drawn on a log10 scale
    expect_identical(.get_metric_label("xc50", "A", "label-test"), "log10(Crossing dose)")
  })
  expect_warning(label <- .get_metric_label("ec50", "GR", "no-such-type"), "'no-such-type' is not registered")
  expect_identical(label, gDRutils::prettify_flat_metrics("ec50_GR", human_readable = TRUE))
})
