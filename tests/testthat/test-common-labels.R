context("Test labels of the concentration and the response axes")

micro_m <- "\U00B5M"
slot_names <- c("DrugName", "DrugName_2")
slot_ids <- c("Gnumber", "Gnumber_2")
dt_pairs <- data.table::data.table(
  DrugName = c("A", "B"), Gnumber = c("G1", "G2"),
  DrugName_2 = c("C", "D"), Gnumber_2 = c("G3", "G4")
)

test_that(".as_unit_map checks the units and writes them in the canonical spelling", {
  expect_null(.as_unit_map(NULL))
  expect_identical(.as_unit_map("nM"), "nM")
  expect_identical(.as_unit_map(micro_m), "uM")
  expect_identical(.as_unit_map(c(G1 = "NM", G2 = "mg/ml", G3 = "UM")), c(G1 = "nM", G2 = "mg/mL", G3 = "uM"))

  expect_error(.as_unit_map("furlong"), "unknown concentration unit")
  expect_error(.as_unit_map(c(G1 = "nM", G2 = "furlong")), "unknown concentration unit")
  expect_error(.as_unit_map(NA_character_), "conc_unit")
  expect_error(.as_unit_map(character(0)), "conc_unit")
  expect_error(.as_unit_map(1), "conc_unit")
  # several units need the drugs they belong to
  expect_error(.as_unit_map(c("nM", "uM")), "conc_unit")
  expect_error(.as_unit_map(c(G1 = "nM", G1 = "uM")), "conc_unit")
})

test_that(".as_unit_map reads the table of the stored units", {
  stored <- data.table::data.table(drug = c("G1", "G2"), unit = c("nM", "uM"),
                                   unit_source = c("declared", "assumed"), converted_from = NA_character_)
  expect_identical(.as_unit_map(stored), c(G1 = "nM", G2 = "uM"))
  expect_null(.as_unit_map(stored[0]))
  expect_error(.as_unit_map(data.table::data.table(drug = "G1")), "conc_unit")

  # a table that a user spelled differently is read as the other forms are
  expect_identical(.as_unit_map(data.table::data.table(drug = "G1", unit = micro_m)), c(G1 = "uM"))

  # the table that the data of an object gives, with units that were set on the object
  se <- gDRutils::get_synthetic_data("small")[[gDRutils::get_supported_experiments("sa")]]
  se <- gDRutils::set_drug_units(se, c(G00002 = "nM", G00003 = "mg/mL"))
  # the other drugs of the object have no record and read as assumed micromolar, with a warning
  drug <- suppressWarnings(gDRutils::get_drug_units(se))
  expect_identical(.as_unit_map(drug)[c("G00002", "G00003")], c(G00002 = "nM", G00003 = "mg/mL"))
})

test_that(".axis_units finds the unit of a drug by identifier, then by name, in either slot", {
  unit_map <- c(G1 = "nM", G4 = "mg/mL", C = "pM")
  axis_units <- function(unit_map, drugs, dt = dt_pairs) .axis_units(unit_map, dt, drugs, slot_names, slot_ids)

  expect_identical(axis_units(NULL, "A"), "uM")
  expect_identical(axis_units(unit_map, "A"), "nM") # by identifier
  expect_identical(axis_units(unit_map, "B"), "uM") # not named: micromolar
  expect_identical(axis_units(unit_map, "D"), "mg/mL") # drug in the second slot
  expect_identical(axis_units(unit_map, "C"), "pM") # by name, its identifier is not named
  expect_identical(axis_units(c(G2 = "nM", B = "pM"), "B"), "nM") # the identifier comes first

  # several drugs on one axis: every unit once, in the order of the drugs
  expect_identical(axis_units(unit_map, c("A", "D")), c("nM", "mg/mL"))
  expect_identical(axis_units(unit_map, c("A", "B")), c("nM", "uM"))
  expect_identical(axis_units(c(G1 = "nM", G2 = "nM"), c("A", "B")), "nM")
  expect_identical(axis_units(unit_map, character(0)), "uM")

  # one unit is the unit of every drug
  expect_identical(axis_units("nM", c("A", "B")), "nM")

  # without identifier columns the drugs are found by name
  by_name <- dt_pairs[, c("DrugName", "DrugName_2")]
  expect_identical(axis_units(c(A = "nM"), "A", by_name), "nM")
  expect_identical(axis_units(c(G1 = "nM"), "A", by_name), "uM")
  expect_identical(.axis_units(c(G1 = "nM"), NULL, "A", slot_names, slot_ids), "uM")
})

test_that("the text of a unit has the micro sign, as the labels always had it", {
  expect_identical(.unit_label("uM"), micro_m)
  expect_identical(.unit_label("nM"), "nM")
  expect_identical(.unit_label("mg/mL"), "mg/mL")
  expect_identical(.unit_label("ug/mL"), "\U00B5g/mL")
  expect_identical(.unit_label(c("nM", "uM")), paste0("nM, ", micro_m))

  # the default text is the text that was written into the labels
  expect_identical(sprintf("%s [%s]", "drug", .unit_label(.DEFAULT_CONC_UNIT)), "drug [\U00B5M]")
})

test_that("the label of a concentration axis is the one the plots always had for micromolar", {
  expect_identical(.conc_axis_label("Concentration", "uM"),
                   bquote(.("Concentration") ~ "[" ~ mu * M ~ "]"))
  expect_identical(.conc_axis_label("Concentration", "nM"),
                   bquote(.("Concentration") ~ "[" ~ .("nM") ~ "]"))
  expect_identical(.conc_axis_label("drug_001", c("nM", "uM")),
                   bquote(.("drug_001") ~ "[" ~ .(paste0("nM, ", micro_m)) ~ "]"))

  expect_identical(.drug_axis_text("A", NULL, dt_pairs), "A [\U00B5M]")
  expect_identical(.drug_axis_text("A", c(G1 = "nM"), dt_pairs), "A [nM]")
  expect_identical(.drug_axis_text("D", c(G4 = "ug/mL"), dt_pairs), "D [\U00B5g/mL]")
})

test_that(".normalization_label reads the label of the experiment type, and falls back", {
  expect_identical(.normalization_label("GR"), "GR")
  expect_identical(.normalization_label("RV", NULL), "RV")

  # the labels of the built-in types, by name and by key, are the ones that the registry declares (the
  # registry is the contract, not a string: gDRutils can declare other labels, or other ids for a type)
  expect_identical(.normalization_label("RV", "single-agent"), registry_label("single-agent", "RV"))
  expect_identical(.normalization_label("GR", "single-agent"), registry_label("single-agent", "GR"))
  expect_identical(.normalization_label("GR", "sa"), registry_label("single-agent", "GR"))
  expect_identical(.normalization_label("GR", "combination"), registry_label("combination", "GR"))
  expect_identical(.normalization_label("RV", "time-course"), registry_label("time-course", "RV"))
  expect_identical(.normalization_label("GR", "time-course"), registry_label("time-course", "GR"))
  # an id that a type does not declare keeps the id, whichever ids the registry declares for the type
  expect_identical(.normalization_label("NGR", "single-agent"), registry_label("single-agent", "NGR"))
  expect_identical(.normalization_label("NGR", "time-course"), registry_label("time-course", "NGR"))

  # a type that is not known
  expect_identical(.normalization_label("GR", "no-such-type"), "GR")
  expect_identical(.normalization_label("GR", "no-such-type", fallback = "x"), "x")
})

test_that(".normalization_label reads the label of a registered type", {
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
    expect_identical(.normalization_label("EI", "gdrplots-test-ei"), "Enzyme inhibition (percent)")
    expect_identical(.normalization_label("EI", "gdrplotsei"), "Enzyme inhibition (percent)")
    expect_identical(.normalization_label("RV", "gdrplots-test-ei"), "RV")
    expect_identical(.normalization_title("EI", "gdrplots-test-ei"), "Enzyme inhibition (percent)")
  })
  # the type is gone with the registration
  expect_identical(.normalization_label("EI", "gdrplots-test-ei"), "EI")
})

test_that(".normalization_label and .normalization_title fall back for the ids that a type does not declare", {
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
    expect_identical(.normalization_label("RV", "gdrplots-test-part"), "Viability (relative)")
    expect_identical(.normalization_label("NGR", "gdrplots-test-part"), "Normalized growth rate")
    # GR is not declared: the id, or the title that the report always had
    expect_identical(.normalization_label("GR", "gdrplots-test-part"), "GR")
    expect_identical(.normalization_title("GR", "gdrplots-test-part"), "GR Value")
    expect_identical(.normalization_title("NGR", "gdrplots-test-part"), "Normalized growth rate")
  })
})

test_that(".normalization_title keeps the titles of the report without a type", {
  expect_identical(.normalization_title("RV"), "Relative Viability")
  expect_identical(.normalization_title("GR"), "GR Value")
  expect_identical(.normalization_title("NGR"), "NGR")
  expect_identical(.normalization_title("GR", "no-such-type"), "GR Value")

  # with a type, the title is the label of the registry, and the title without a type for an id that the type
  # does not declare
  expect_identical(.normalization_title("GR", "single-agent"), registry_label("single-agent", "GR", "GR Value"))
  expect_identical(.normalization_title("RV", "single-agent"),
                   registry_label("single-agent", "RV", "Relative Viability"))
  expect_identical(.normalization_title("NGR", "single-agent"), registry_label("single-agent", "NGR"))
})

test_that(".conc_axis_ticks keeps the decades the axis always had and adds the ones that the data reach", {
  usual <- .conc_axis_ticks(c(-3.5, 2.5))
  expect_equal(usual$breaks, -5:2)
  expect_identical(usual$labels, c("1e-5", "1e-4", as.character(10 ^ (-3:2))))

  # data in nanomolar reach 10000
  nano <- .conc_axis_ticks(c(-0.5, 4.5))
  expect_equal(nano$breaks, -5:4)
  expect_identical(nano$labels[-(1:8)], c("1000", "10000"))
  expect_identical(nano$labels[1:8], usual$labels)

  # and picomolar data go below 1e-5
  pico <- .conc_axis_ticks(c(-7.5, 0.5))
  expect_equal(pico$breaks, -7:2)
  expect_identical(pico$labels[1:3], c("1e-7", "1e-6", "1e-5"))
})
