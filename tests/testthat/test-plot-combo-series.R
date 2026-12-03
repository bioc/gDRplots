combo_tables <- function(name) {
  se <- gDRutils::get_synthetic_data(name)[[gDRutils::get_supported_experiments("combo")]]
  list(metrics = gDRutils::convert_se_assay_to_dt(se, "Metrics"),
       average = gDRutils::convert_se_assay_to_dt(se, "Averaged"))
}

test_that("plot_dose_response_combo_series draws a co-treatment pair", {
  dt <- combo_tables("combo_2dose_nonoise")
  view <- .cotreatment_series_view(dt$metrics, dt$average, "drug_002", "drug_026", "drug_2")
  exp_labels <- c("drug_002 alone", "drug_002 + drug_026 0.2 \u00b5M", "drug_002 + drug_026 1 \u00b5M")
  expect_identical(view$labels, exp_labels)
  expect_true(all(view$metrics[["DrugName"]] %in% exp_labels))
  expect_setequal(unique(view$averaged[["DrugName"]]), exp_labels)
  expect_length(view$colors, 3)

  cls <- unique(dt$metrics[["CellLineName"]])
  plt <- plot_dose_response_combo_series(dt$metrics, dt$average, "drug_002", "drug_026", cls,
                                         layout = "cotreatment", normalization_type = "RV")
  expect_true(inherits(plt, "patchwork"))
  # every panel has the three curves in its legend, in the same order and colours
  for (i in seq_along(cls)) {
    sc <- ggplot2::ggplot_build(plt[[i]])$plot$scales$get_scales("colour")
    expect_identical(sc$get_limits(), exp_labels)
  }
})

test_that("plot_dose_response_combo_series draws a co-dilution pair", {
  dt <- combo_tables("combo_matrix_small")
  view <- .codilution_series_view(dt$metrics, dt$average, "drug_004", "drug_021", ratio = 1)
  pair <- "drug_004 + drug_021 (1:1)"
  expect_identical(view$labels, c("drug_004", "drug_021", pair))
  # the pair is plotted along the total concentration of both drugs
  diag_avg <- dt$average[DrugName == "drug_004" & DrugName_2 == "drug_021" & Concentration > 0 &
                           abs(log10(Concentration_2 / Concentration)) < 0.05]
  expect_setequal(round(view$averaged[DrugName == pair][["Concentration"]], 6),
                  round(diag_avg[["Concentration"]] + diag_avg[["Concentration_2"]], 6))
  expect_true(all(view$metrics[DrugName == pair][["dilution_drug"]] == "codilution"))

  cls <- unique(dt$metrics[["CellLineName"]])
  plt <- plot_dose_response_combo_series(dt$metrics, dt$average, "drug_004", "drug_021", cls,
                                         layout = "codilution", ratio = 1, normalization_type = "RV",
                                         colors_vec = c("red", "blue", "black"), n_col = 2L)
  expect_true(inherits(plt, "patchwork"))

  # a matrix pair has many ratios, so one has to be chosen
  expect_error(plot_dose_response_combo_series(dt$metrics, dt$average, "drug_004", "drug_021", cls),
               "choose one with 'ratio'")
  expect_error(plot_dose_response_combo_series(dt$metrics, dt$average, "drug_004", "no_drug", cls,
                                               layout = "cotreatment"),
               "no cotreatment data")
  expect_error(plot_dose_response_combo_series(dt$metrics, dt$average, "drug_004", "drug_021", cls,
                                               layout = "matrix"),
               "layout")
})
