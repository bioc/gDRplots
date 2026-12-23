# The normalization type that a plot draws comes from the record of the experiment type: the default is
# the first value its fit profile slices by, and a value the type does not declare is an error.

# A type in the single-agent group whose only normalization is EI (enzyme inhibition)
with_ei_type <- function(code) {
  on.exit(
    if (exists("toy-ei", envir = gDRutils:::.fit_profile_env, inherits = FALSE)) {
      rm(list = "toy-ei", envir = gDRutils:::.fit_profile_env)
    },
    add = TRUE
  )
  gDRutils::with_experiment_types({
    gDRutils::register_fit_profile("toy-ei", slicing_cols = "normalization_type",
                                   slicing_values = "EI", input_assay = "Averaged")
    gDRutils::register_experiment_type(
      name = "toy-ei", key = "tei", group = sa_name,
      nested_roles = "concentration",
      assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
      fit_profiles = "toy-ei",
      normalizations = list(
        list(id = "EI", label = "Enzyme inhibition (fraction)",
             description = "Supplied by the user in the Normalized assay",
             direction = "lower_is_stronger", unit = "dimensionless")
      )
    )
    code
  })
}

test_that(".get_preferred_normalizations puts the values of the fit profile first", {
  for (type in c(sa_name, combo_name, gDRutils::get_supported_experiments("cd"))) {
    preferred <- .get_preferred_normalizations(type)
    expect_identical(preferred[1L], "GR")
    expect_setequal(preferred, gDRutils::get_experiment_normalizations(type))
  }
  expect_identical(.get_preferred_normalizations(sa_key), .get_preferred_normalizations(sa_name))
  with_ei_type(expect_identical(.get_preferred_normalizations("toy-ei"), "EI"))
})

test_that(".resolve_normalization_type gives the default of the type, whatever the rows hold", {
  dt_rv <- data.table::data.table(normalization_type = "RV", x = 1)
  expect_identical(.resolve_normalization_type(NULL), "GR")
  expect_identical(suppressWarnings(.resolve_normalization_type(NULL, dt_rv)), "GR")
  expect_identical(suppressWarnings(.resolve_normalization_type(NULL, dt_rv, combo_name)), "GR")
  expect_identical(.resolve_normalization_type("RV", dt_rv), "RV")
  with_ei_type(expect_identical(.resolve_normalization_type(NULL, experiment_type = "tei"), "EI"))
})

test_that(".resolve_normalization_type names a type that the experiment type does not declare", {
  expect_error(.resolve_normalization_type("EI"),
               "normalization_type 'EI' is not declared by the experiment type 'single-agent'",
               class = "gDRplots_normalization_undeclared")
  with_ei_type({
    expect_error(.resolve_normalization_type("GR", experiment_type = "toy-ei"),
                 "declared: EI", class = "gDRplots_normalization_undeclared")
    expect_identical(.resolve_normalization_type("EI", experiment_type = "toy-ei"), "EI")
  })
  expect_error(.resolve_normalization_type(c("GR", "RV")), "normalization_type")
  expect_error(.resolve_normalization_type("GR", experiment_type = 1), "experiment_type")
})

test_that(".resolve_normalization_type warns about a requested type that is not in the rows", {
  dt_gr <- data.table::data.table(normalization_type = "GR", x = 1)
  expect_warning(.resolve_normalization_type("RV", dt_gr), "'RV' is not in the rows to plot \\(in the rows: GR\\)",
                 class = "gDRplots_normalization_absent")
  # no rows, or rows without the column: nothing to compare with, so no warning
  expect_no_warning(.resolve_normalization_type("RV", dt_gr[0]))
  expect_no_warning(.resolve_normalization_type("RV", data.table::data.table(x = 1)))
  expect_no_warning(.resolve_normalization_type(NULL, dt_gr[0]))
})

test_that(".resolve_normalization_type warns about a default that is not in the rows and names one that is", {
  dt_rv <- data.table::data.table(normalization_type = "RV", x = 1)
  expect_warning(
    res <- .resolve_normalization_type(NULL, dt_rv),
    paste0("the default normalization_type 'GR' of the experiment type 'single-agent' is not in the rows to plot ",
           "\\(in the rows: RV\\), so there is nothing to draw; pass normalization_type = \"RV\" to plot it"),
    class = "gDRplots_normalization_absent"
  )
  expect_identical(res, "GR")
  expect_no_warning(.resolve_normalization_type(NULL, data.table::data.table(normalization_type = c("RV", "GR"))))
  # no declared normalization in the rows: nothing to suggest
  expect_warning(.resolve_normalization_type(NULL, data.table::data.table(normalization_type = "EI")),
                 "\\(in the rows: EI\\), so there is nothing to draw$", class = "gDRplots_normalization_absent")
})

test_that(".resolve_normalization_type keeps GR and RV for a type that is not registered", {
  expect_identical(.resolve_normalization_type(NULL, experiment_type = "no-such-type"), "GR")
  expect_identical(.resolve_normalization_type("RV", experiment_type = "no-such-type"), "RV")
  expect_error(.resolve_normalization_type("EI", experiment_type = "no-such-type"),
               class = "gDRplots_normalization_undeclared")
})

test_that("plot_dose_response_sa draws the normalization of a registered type and labels it", {
  se <- gDRutils::get_synthetic_data("small")[[sa_name]]
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
  drug <- unique(dt_metrics[["DrugName"]])[1L]
  ei_metrics <- dt_metrics[normalization_type == "GR"][, normalization_type := "EI"]
  ei_average <- dt_average[normalization_type == "GR"][, normalization_type := "EI"]

  with_ei_type({
    plt <- plot_dose_response_sa(ei_metrics, ei_average, selection_name = drug, group_var = "CellLineName",
                                 experiment_type = "toy-ei")
    expect_identical(plt[["labels"]][["y"]], "Enzyme inhibition (fraction)")
    gr <- plot_dose_response_sa(dt_metrics[normalization_type == "GR"], dt_average[normalization_type == "GR"],
                                selection_name = drug, group_var = "CellLineName")
    # the EI rows are the GR rows under another id, so the drawn data are the same
    expect_equal(ggplot2::ggplot_build(plt)[["data"]], ggplot2::ggplot_build(gr)[["data"]])
    expect_error(plot_dose_response_sa(ei_metrics, ei_average, selection_name = drug, group_var = "CellLineName",
                                       normalization_type = "GR", experiment_type = "toy-ei"),
                 class = "gDRplots_normalization_undeclared")
  })
  # without the type, EI is not a normalization the plot knows
  expect_error(plot_dose_response_sa(ei_metrics, ei_average, selection_name = drug, group_var = "CellLineName",
                                     normalization_type = "EI"),
               class = "gDRplots_normalization_undeclared")
})
