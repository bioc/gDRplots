combo_tables <- function(name) {
  se <- gDRutils::get_synthetic_data(name)[[gDRutils::get_supported_experiments("combo")]]
  list(metrics = gDRutils::convert_se_assay_to_dt(se, "Metrics"),
       average = gDRutils::convert_se_assay_to_dt(se, "Averaged"))
}
id_cols <- list(drug_name = "DrugName", drug_name_2 = "DrugName_2",
                conc = "Concentration", conc_2 = "Concentration_2")
panel_scales <- function(plt, n) {
  lapply(seq_len(n), function(i) ggplot2::ggplot_build(plt[[i]])$plot$scales$get_scales("colour"))
}

test_that("plot_dose_response_combo_series draws a co-treatment pair", {
  dt <- combo_tables("combo_2dose_nonoise")
  pair_tables <- .get_pair_tables(dt$metrics, dt$average, "drug_002", "drug_026", id_cols)
  series <- .get_cotreatment_series(pair_tables, "drug_002", "drug_026", "drug_2", id_cols)
  # the concentrations are formatted together, as in the heatmap labels
  exp_labels <- c("drug_002 alone", "drug_002 + drug_026 (0.2)", "drug_002 + drug_026 (1.0)")
  expect_identical(series$labels, exp_labels)
  expect_setequal(unique(series$metrics[["DrugName"]]), exp_labels)
  expect_setequal(unique(series$averaged[["DrugName"]]), exp_labels)
  expect_length(series$colors, 3)

  # the point of a curve at concentration 0 of the diluted drug is the fixed drug alone
  zero <- series$averaged[Concentration == 0 & Concentration_2 > 0]
  expect_gt(NROW(zero), 0)
  expect_identical(zero[["DrugName"]], ifelse(zero[["Concentration_2"]] < 0.5, exp_labels[2], exp_labels[3]))

  # the same curve has the same colour in every panel
  cls <- unique(dt$metrics[["CellLineName"]])
  plt <- plot_dose_response_combo_series(dt$metrics, dt$average, "drug_002", "drug_026", cls,
                                         layout = "cotreatment", normalization_type = "RV")
  expect_s3_class(plt, "patchwork")
  scales <- panel_scales(plt, length(cls))
  for (sc in scales) {
    expect_identical(sc$get_limits(), exp_labels)
    expect_identical(sc$map(exp_labels), scales[[1]]$map(exp_labels))
  }

  # drug 1 at fixed concentrations gives the same curves
  swap_met <- data.table::copy(dt$metrics)
  swap_met[, c("DrugName", "DrugName_2") := list(DrugName_2, DrugName)]
  swap_met[, dilution_drug := unname(c(drug_1 = "drug_2", drug_2 = "drug_1", codilution = "codilution")[dilution_drug])]
  swap_avg <- data.table::copy(dt$average)
  swap_avg[, c("DrugName", "DrugName_2", "Concentration", "Concentration_2") :=
             list(DrugName_2, DrugName, Concentration_2, Concentration)]
  swapped <- .get_cotreatment_series(.get_pair_tables(swap_met, swap_avg, "drug_026", "drug_002", id_cols),
                                     "drug_026", "drug_002", "drug_1", id_cols)
  expect_identical(swapped$labels, exp_labels)
  expect_equal(sort(swapped$averaged[["Concentration"]]), sort(series$averaged[["Concentration"]]))

  # close fixed concentrations keep apart labels
  close_met <- data.table::copy(dt$metrics)
  close_met[abs(cotrt_value - 0.2) < 1e-9, cotrt_value := 0.101]
  close_met[abs(cotrt_value - 1) < 1e-9, cotrt_value := 0.104]
  close_avg <- data.table::copy(dt$average)
  close_avg[abs(Concentration_2 - 0.2) < 1e-9, Concentration_2 := 0.101]
  close_avg[abs(Concentration_2 - 1) < 1e-9, Concentration_2 := 0.104]
  close <- .get_cotreatment_series(.get_pair_tables(close_met, close_avg, "drug_002", "drug_026", id_cols),
                                   "drug_002", "drug_026", "drug_2", id_cols)
  expect_identical(close$labels, c("drug_002 alone", "drug_002 + drug_026 (0.101)", "drug_002 + drug_026 (0.104)"))
  expect_s3_class(plot_dose_response_combo_series(close_met, close_avg, "drug_002", "drug_026", cls,
                                                  layout = "cotreatment"),
                  "patchwork")

  expect_warning(plot_dose_response_combo_series(dt$metrics, dt$average, "drug_002", "drug_026", cls,
                                                 layout = "cotreatment", ratio = 1),
                 "'ratio' is used only")
  expect_error(plot_dose_response_combo_series(dt$metrics, dt$average, "drug_002", "no_drug", cls,
                                               layout = "cotreatment"),
               "no cotreatment data")
})

test_that("plot_dose_response_combo_series draws a co-dilution pair", {
  dt <- combo_tables("combo_matrix_small")
  # a co-dilution at ratio 0.1, taken from a diagonal of the matrix (the synthetic co-dilution
  # data have only ratio 1)
  codil_met <- dt$metrics[dilution_drug != "codilution" | abs(log10(ratio) + 1) < 0.01]
  on_diag <- dt$average[["Concentration"]] == 0 | dt$average[["Concentration_2"]] == 0 |
    abs(log10(dt$average[["Concentration_2"]] / dt$average[["Concentration"]]) + 1) < 0.01
  codil_avg <- dt$average[on_diag]
  pair_tables <- .get_pair_tables(codil_met, codil_avg, "drug_004", "drug_021", id_cols)
  pair <- "drug_004 + drug_021 (1:0.1)"

  # the one ratio of the pair is found without being given
  series <- .get_codilution_series(pair_tables, "drug_004", "drug_021", NULL, id_cols)
  expect_identical(series$labels, c("drug_004", "drug_021", pair))
  expect_null(series$colors)
  expect_true(all(series$metrics[DrugName == pair][["dilution_drug"]] == "codilution"))
  # the pair is plotted along the total concentration of both drugs
  diag_avg <- codil_avg[DrugName == "drug_004" & DrugName_2 == "drug_021" & Concentration > 0 & Concentration_2 > 0]
  expect_setequal(round(series$averaged[DrugName == pair][["Concentration"]], 6),
                  round(diag_avg[["Concentration"]] + diag_avg[["Concentration_2"]], 6))

  # a ratio within the rounding of the fits is found, one that is not there stops
  expect_identical(.get_codilution_series(pair_tables, "drug_004", "drug_021", 0.104, id_cols)$labels[3], pair)
  expect_error(.get_codilution_series(pair_tables, "drug_004", "drug_021", 3, id_cols),
               "no co-dilution fits with ratio 3")

  # a cell line without one of the curves keeps the legend of the others
  cls <- unique(codil_met[["CellLineName"]])
  part_met <- codil_met[!(CellLineName == cls[1] & dilution_drug == "drug_2")]
  part_avg <- codil_avg[!(CellLineName == cls[1] & Concentration == 0 & Concentration_2 > 0)]
  plt <- plot_dose_response_combo_series(part_met, part_avg, "drug_004", "drug_021", cls,
                                         normalization_type = "RV", colors_vec = c("red", "blue", "black"),
                                         ncol = 2L)
  expect_s3_class(plt, "patchwork")
  for (sc in panel_scales(plt, length(cls))) {
    expect_identical(sc$get_limits(), c("drug_004", "drug_021", pair))
    expect_identical(unname(sc$map(c("drug_004", "drug_021", pair))), c("red", "blue", "black"))
  }

  # a cell line without data is left out with a warning
  expect_warning(plot_dose_response_combo_series(codil_met, codil_avg, "drug_004", "drug_021",
                                                 c(cls, "no_such_cell_line"), normalization_type = "RV"),
                 "no_such_cell_line")

  # the full matrix has many ratios, so one has to be chosen
  expect_error(plot_dose_response_combo_series(dt$metrics, dt$average, "drug_004", "drug_021", cls),
               "choose one with 'ratio'")
  expect_warning(plot_dose_response_combo_series(codil_met, codil_avg, "drug_004", "drug_021", cls,
                                                 fixed_drug = "drug_1"),
                 "'fixed_drug' is used only")
  expect_error(plot_dose_response_combo_series(dt$metrics[, -"ratio"], dt$average, "drug_004", "drug_021", cls),
               "ratio")
  expect_error(plot_dose_response_combo_series(dt$metrics, dt$average[, -"Concentration_2"],
                                               "drug_004", "drug_021", cls, ratio = 1),
               "Concentration_2")
  expect_error(plot_dose_response_combo_series(dt$metrics, dt$average, "drug_004", "drug_021", cls,
                                               layout = "matrix"),
               "layout")
})

test_that("plot_dose_response_combo_series labels the axis and the legend with the units of the drugs", {
  dt <- combo_tables("combo_2dose_nonoise")
  cls <- unique(dt$metrics[["CellLineName"]])
  id_1 <- unique(dt$metrics[["Gnumber"]][dt$metrics[["DrugName"]] == "drug_002"])
  id_2 <- unique(dt$metrics[["Gnumber_2"]][dt$metrics[["DrugName_2"]] == "drug_026"])
  units <- stats::setNames(c("nM", "pM"), c(id_1, id_2))
  micromolar <- function(name) bquote(.(name) ~ "[" ~ mu * M ~ "]")
  unit_label <- function(name, unit) bquote(.(name) ~ "[" ~ .(unit) ~ "]")
  call_plot <- function(metrics = dt$metrics, average = dt$average, d1 = "drug_002", d2 = "drug_026", ...) {
    plot_dose_response_combo_series(metrics, average, d1, d2, cls,
                                    layout = "cotreatment", normalization_type = "RV", ...)
  }
  legend_title <- function(plt) plt[[1]]$guides$guides$colour$params$title

  # by default as before
  plt <- call_plot()
  expect_identical(plt[[1]][["labels"]][["x"]], micromolar("Concentration"))
  expect_identical(plt[[1]][["labels"]][["y"]], "RV")
  expect_identical(legend_title(plt), micromolar("drug_026"))

  # the diluted drug (drug 1) is on the axis, the fixed drug (drug 2) is in the legend title
  plt <- call_plot(conc_unit = units)
  expect_true(all(vapply(seq_along(cls), function(i) {
    identical(plt[[i]][["labels"]][["x"]], unit_label("Concentration", "nM"))
  }, logical(1))))
  expect_identical(legend_title(plt), unit_label("drug_026", "pM"))

  # drug 1 at fixed concentrations: the tables with the drugs swapped between the slots
  swap_met <- data.table::copy(dt$metrics)
  swap_met[, c("DrugName", "DrugName_2", "Gnumber", "Gnumber_2") := list(DrugName_2, DrugName, Gnumber_2, Gnumber)]
  swap_met[, dilution_drug := unname(c(drug_1 = "drug_2", drug_2 = "drug_1", codilution = "codilution")[dilution_drug])]
  swap_avg <- data.table::copy(dt$average)
  swap_avg[, c("DrugName", "DrugName_2", "Gnumber", "Gnumber_2", "Concentration", "Concentration_2") :=
             list(DrugName_2, DrugName, Gnumber_2, Gnumber, Concentration_2, Concentration)]
  plt <- call_plot(swap_met, swap_avg, "drug_026", "drug_002", conc_unit = units, fixed_drug = "drug_1")
  expect_identical(plt[[1]][["labels"]][["x"]], unit_label("Concentration", "nM"))
  expect_identical(legend_title(plt), unit_label("drug_026", "pM"))
  plt <- call_plot(swap_met, swap_avg, "drug_026", "drug_002", fixed_drug = "drug_1")
  expect_identical(plt[[1]][["labels"]][["x"]], micromolar("Concentration"))
  expect_identical(legend_title(plt), micromolar("drug_026"))

  # the label of the response
  expect_identical(call_plot(experiment_type = "combination")[[1]][["labels"]][["y"]],
                   registry_label("combination", "RV"))
  expect_identical(call_plot(experiment_type = "no-such-type")[[1]][["labels"]][["y"]], "RV")
  expect_error(call_plot(conc_unit = "furlong"), "unknown concentration unit")
})

test_that("the co-dilution series has the units of both drugs on its axis", {
  dt <- combo_tables("combo_matrix_small")
  cls <- unique(dt$metrics[["CellLineName"]])
  id_1 <- unique(dt$metrics[["Gnumber"]][dt$metrics[["DrugName"]] == "drug_004"])
  id_2 <- unique(dt$metrics[["Gnumber_2"]][dt$metrics[["DrugName_2"]] == "drug_021"])
  call_plot <- function(...) {
    plot_dose_response_combo_series(dt$metrics, dt$average, "drug_004", "drug_021", cls,
                                    layout = "codilution", ratio = 1, normalization_type = "RV", ...)
  }
  unit_label <- function(unit) bquote(.("Concentration") ~ "[" ~ .(unit) ~ "]")

  expect_identical(call_plot()[[1]][["labels"]][["x"]], bquote(.("Concentration") ~ "[" ~ mu * M ~ "]"))
  expect_identical(call_plot(conc_unit = stats::setNames(c("nM", "nM"), c(id_1, id_2)))[[1]][["labels"]][["x"]],
                   unit_label("nM"))
  expect_identical(call_plot(conc_unit = stats::setNames(c("nM", "pM"), c(id_1, id_2)))[[1]][["labels"]][["x"]],
                   unit_label("nM, pM"))
})

test_that(".get_cotreatment_series puts the unit of the fixed drug in the legend title", {
  dt <- combo_tables("combo_2dose_nonoise")
  pair_tables <- .get_pair_tables(dt$metrics, dt$average, "drug_002", "drug_026", id_cols)
  series <- .get_cotreatment_series(pair_tables, "drug_002", "drug_026", "drug_2", id_cols)
  expect_identical(series$legend_title, bquote(.("drug_026") ~ "[" ~ mu * M ~ "]"))
  series <- .get_cotreatment_series(pair_tables, "drug_002", "drug_026", "drug_2", id_cols, fixed_unit = "nM")
  expect_identical(series$legend_title, bquote(.("drug_026") ~ "[" ~ .("nM") ~ "]"))
})

test_that("plot_dose_response_combo_series warns once about a fit source without rows", {
  dt <- combo_tables("combo_2dose_nonoise")
  cls <- unique(dt$metrics[["CellLineName"]])
  expect_gt(length(cls), 1L)
  msg <- "fit_source 'no_such_source' for normalization type 'RV'; the fit sources of the data are: 'gDR'"

  # one warning for the call, not one for each cell line; the panels have no data
  warns <- testthat::capture_warnings(
    plt <- plot_dose_response_combo_series(dt$metrics, dt$average, "drug_002", "drug_026", cls,
                                           layout = "cotreatment", normalization_type = "RV",
                                           fit_source = "no_such_source"))
  expect_length(warns, 1L)
  expect_match(warns, msg, fixed = TRUE)
  expect_s3_class(plt, "patchwork")
  # no curves in any panel, the averaged values are there
  for (i in seq_along(cls)) {
    expect_length(get_layer_data(plt[[i]], geom = "GeomLine"), 0L)
    expect_length(get_layer_data(plt[[i]], geom = "GeomPoint"), 1L)
  }

  # a fit source of the table gives no warning, and its curves
  dt_two <- add_second_fit_source(dt$metrics)
  curves <- function(src) {
    expect_warning(
      plt <- plot_dose_response_combo_series(dt_two, dt$average, "drug_002", "drug_026", cls,
                                             layout = "cotreatment", normalization_type = "RV", fit_source = src),
      NA)
    get_layer_data(plt[[1]], geom = "GeomLine")[[1]]
  }
  expect_gt(NROW(curves("gDR")), 0L)
  expect_false(isTRUE(all.equal(curves("gDR")[["y"]], curves("alt")[["y"]])))
})
