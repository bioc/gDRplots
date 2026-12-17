context("Test dose-response combo")

test_that("plot_dose_response_combo works as expected", {
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

  cl_name <- "cellline_BC"
  drug1_name <- "drug_011"
  drug2_name <- "drug_021"
  cl_clid <- unique(dt_average[CellLineName == cl_name, ]$clid)

  plt_1 <- plot_dose_response_combo(dt_average = dt_average,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name)
  expect_is(plt_1, "gg")
  expect_equal(plt_1[["labels"]][["y"]], "GR")
  expect_length(plt_1[["layers"]], 3)
  expect_equal(plt_1[["labels"]][["title"]], sprintf("%s (%s)", cl_name, cl_clid))

  normalization_type <- "RV"
  plt_2 <- plot_dose_response_combo(dt_average = dt_average,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name,
                                    normalization_type = normalization_type)
  expect_is(plt_2, "gg")
  expect_equal(plt_2[["labels"]][["y"]], normalization_type)

  plt_3 <- plot_dose_response_combo(dt_average = dt_average,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name,
                                    colors_vec = c("#FFA500", "#8B0000"))
  expect_is(plt_3, "gg")
  expect_equal(plt_3[["labels"]][["y"]], "GR")
  expect_true(any(grepl("#FFA500", plt_3[["plot_env"]][["colormap"]])))
  expect_true(any(grepl("#8B0000", plt_3[["plot_env"]][["colormap"]])))

  plt_4 <- plot_dose_response_combo(dt_average = dt_average,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name,
                                    colors_vec = c("pinky", "blackish"))
  expect_is(plt_4, "gg")
  expect_equal(plt_4[["labels"]][["y"]], "GR")
  expect_true(all(plt_4[["plot_env"]][["colormap"]] ==
                    .get_combo_curves_colors(as.factor(unique(dt_average[["Concentration_2"]])))
  )) # default colors when invalid `colors_vec`

  plt_5 <- plot_dose_response_combo(dt_average = dt_average,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name,
                                    split_by_conc = TRUE)
  expect_is(plt_5, "gg")
  expect_equal(plt_5[["labels"]][["y"]], "GR")
  expect_equal(plt_5[["labels"]][["title"]], sprintf("%s (%s)", cl_name, cl_clid))
  expect_true(NROW(plt_5[["facet"]][["params"]]) > 0) # plot is faceted
  expect_true(grepl("conc_2", names(plt_5[["facet"]][["params"]][["facets"]])))

  sel_conc <- c(0, 0.1, 1.0)
  sel_colors <- c("#00008B", "#FF8C00", "#008B8B")
  dt_average_conc <- dt_average[Concentration_2 %in% sel_conc]
  plt_6 <- plot_dose_response_combo(dt_average = dt_average_conc,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name,
                                    normalization_type = normalization_type,
                                    colors_vec = sel_colors)
  expect_is(plt_6, "gg")
  expect_equal(plt_6[["labels"]][["y"]], "RV")
  expect_equal(as.numeric(names(plt_6[["plot_env"]][["colormap"]])), sel_conc)
  expect_equal(unname(plt_6[["plot_env"]][["colormap"]]), sel_colors)

  expect_error(plot_dose_response_combo(dt_average = unlist(dt_average),
                                        drug1_name = drug1_name,
                                        drug2_name = drug2_name,
                                        cl_name = cl_name),
               "Assertion on 'dt_average' failed: Must be a data.table")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = 1,
                                        drug2_name = drug2_name,
                                        cl_name = cl_name),
               "Assertion on 'drug1_name' failed: Must be of type 'string'")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = "drug_XX",
                                        drug2_name = drug2_name,
                                        cl_name = cl_name),
               "Assertion on 'drug1_name' failed: Must be element of set")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = drug1_name,
                                        drug2_name = "drug_XX",
                                        cl_name = cl_name),
               "Assertion on 'drug2_name' failed: Must be element of set")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = drug1_name,
                                        drug2_name = drug2_name,
                                        cl_name = 1),
               "Assertion on 'cl_name' failed: Must be of type 'string'")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = drug1_name,
                                        drug2_name = drug2_name,
                                        cl_name = "cellline_XX"),
               "Assertion on 'cl_name' failed: Must be element of set")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = drug1_name,
                                        drug2_name = drug2_name,
                                        cl_name = cl_name,
                                        normalization_type = "AA"),
               "Assertion on 'normalization_type' failed: Must be element of set")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = drug1_name,
                                        drug2_name = drug2_name,
                                        cl_name = cl_name,
                                        colors_vec = 1:5),
               "Assertion on 'colors_vec' failed: Must be of type 'character'")

  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = drug1_name,
                                        drug2_name = drug2_name,
                                        cl_name = cl_name,
                                        split_by_conc = 1),
               "Assertion on 'split_by_conc' failed: Must be of type 'logical flag'")

  # auto-orient: reduce drug1 to 2 dose levels so drug2 has more
  concs_d1 <- sort(unique(
    dt_average[DrugName == drug1_name & Concentration > 0]$Concentration
  ))
  dt_asym <- dt_average[
    !(DrugName == drug1_name & Concentration > 0 &
        !Concentration %in% concs_d1[1:2])
  ]
  plt_7 <- plot_dose_response_combo(dt_average = dt_asym,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name)
  expect_is(plt_7, "gg")
  expect_true(grepl(drug2_name, deparse(plt_7[["labels"]][["x"]])))

  # scenario: DrugName/DrugName_2 columns are factors
  dt_average_factor <- data.table::copy(dt_average)
  dt_average_factor[["DrugName"]] <- factor(dt_average_factor[["DrugName"]])
  dt_average_factor[["DrugName_2"]] <- factor(dt_average_factor[["DrugName_2"]])
  plt_8 <- plot_dose_response_combo(dt_average = dt_average_factor,
                                    drug1_name = drug1_name,
                                    drug2_name = drug2_name,
                                    cl_name = cl_name)
  expect_is(plt_8, "gg")
  expect_equal(plt_8[["labels"]][["title"]], sprintf("%s (%s)", cl_name, cl_clid))

  # scenario: drug1_name/drug2_name passed as factors should fail with a clear type error
  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = factor(drug1_name),
                                        drug2_name = drug2_name,
                                        cl_name = cl_name),
               "Assertion on 'drug1_name' failed: Must be of type 'string', not 'factor'")
  expect_error(plot_dose_response_combo(dt_average = dt_average,
                                        drug1_name = drug1_name,
                                        drug2_name = factor(drug2_name),
                                        cl_name = cl_name),
               "Assertion on 'drug2_name' failed: Must be of type 'string', not 'factor'")
})

test_that("plot_dose_response_combo_panel works as expected", {
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

  cl_name <- "cellline_IB"
  d_names <- unique(dt_average$DrugName)[2:3]

  no_comb_all <- NROW(unique(
    dt_average[CellLineName == cl_name, c("CellLineName", "DrugName", "DrugName_2"), with = FALSE]
  ))
  no_comb <- NROW(unique(
    dt_average[DrugName %in% d_names & CellLineName == cl_name,
               c("CellLineName", "DrugName", "DrugName_2"), with = FALSE]
  ))

  plt_1 <- plot_dose_response_combo_panel(dt_average = dt_average,
                                          cl_name = cl_name)
  expect_is(plt_1, "gg")
  expect_equal(plt_1[["labels"]][["y"]], "GR")
  expect_length(plt_1[["layers"]], 3)
  expect_true(grepl(cl_name, plt_1[["labels"]][["title"]]))

  normalization_type <- "RV"
  plt_2 <- plot_dose_response_combo_panel(dt_average = dt_average,
                                          cl_name = cl_name,
                                          d_names = d_names,
                                          normalization_type = normalization_type)
  expect_is(plt_2, "gg")
  expect_equal(plt_2[["labels"]][["y"]], normalization_type)
  expect_equal(NROW(ggplot2::ggplot_build(plt_2)$data[[1]]), 2 * no_comb) # 0 & 1 line

  plt_3 <- plot_dose_response_combo_panel(dt_average = dt_average,
                                          cl_name = cl_name,
                                          colors_vec = c("#FFA500", "#8B0000"))
  expect_is(plt_3, "gg")
  expect_equal(plt_1[["labels"]][["y"]], "GR")
  expect_true(any(grepl("#FFA500", plt_3[["plot_env"]][["colormap"]])))
  expect_true(any(grepl("#8B0000", plt_3[["plot_env"]][["colormap"]])))

  plt_4 <- plot_dose_response_combo_panel(dt_average = dt_average,
                                          cl_name = cl_name,
                                          colors_vec = c("pinky", "blackish"))
  expect_is(plt_4, "gg")
  expect_equal(plt_4[["labels"]][["y"]], "GR")
  expect_true(all(plt_4[["plot_env"]][["colormap"]] ==
                    .get_combo_curves_colors(as.factor(unique(dt_average[["Concentration_2"]])))
  )) # default colors when invalid `colors_vec`

  plt_5 <- plot_dose_response_combo_panel(dt_average = dt_average,
                                          d_names = c("drug_XX", "drug_YY"),
                                          cl_name = cl_name)
  expect_is(plt_5, "gg")
  expect_equal(plt_5[["labels"]][["y"]], "GR")
  expect_equal(NROW(ggplot2::ggplot_build(plt_5)$data[[1]]), 2 * no_comb_all) # default all drugs when invalid `d_names`

  ls_drug <- c(d_names, "drug_YY")
  no_comb_err <- NROW(unique(
    dt_average[DrugName %in% ls_drug & CellLineName == cl_name,
               c("CellLineName", "DrugName", "DrugName_2"), with = FALSE]
  ))

  plt_6 <- plot_dose_response_combo_panel(dt_average = dt_average,
                                          d_names = ls_drug,
                                          cl_name = cl_name)
  expect_is(plt_6, "gg")
  expect_equal(plt_6[["labels"]][["y"]], "GR")
  expect_equal(NROW(ggplot2::ggplot_build(plt_6)$data[[1]]), 2 * no_comb_err)

  expect_error(plot_dose_response_combo_panel(dt_average = unlist(dt_average),
                                              cl_name = cl_name),
               "Assertion on 'dt_average' failed: Must be a data.table")

  expect_error(plot_dose_response_combo_panel(dt_average = dt_average,
                                              d_names = 1,
                                              cl_name = cl_name),
               "Assertion on 'd_names' failed: Must be of type 'character'")

  expect_error(plot_dose_response_combo_panel(dt_average = dt_average,
                                              cl_name = 1),
               "Assertion on 'cl_name' failed: Must be of type 'string'")

  expect_error(plot_dose_response_combo_panel(dt_average = dt_average,
                                              cl_name = "cellline_XX"),
               "Assertion on 'cl_name' failed: Must be element of set")

  expect_error(plot_dose_response_combo_panel(dt_average = dt_average,
                                              cl_name = cl_name,
                                              normalization_type = "AA"),
               "Assertion on 'normalization_type' failed: Must be element of set")

  expect_error(plot_dose_response_combo_panel(dt_average = dt_average,
                                              cl_name = cl_name,
                                              colors_vec = 1:5),
               "Assertion on 'colors_vec' failed: Must be of type 'character'")

  # auto-orient: asymmetric concentrations across multiple drug pairs
  cl_name_2 <- "cellline_BC"
  drug1_name_2 <- "drug_011"
  drug2_name_2 <- "drug_026"
  concs_d1 <- sort(unique(
    dt_average[DrugName == drug1_name_2 & Concentration > 0]$Concentration
  ))
  concs_d2 <- sort(unique(
    dt_average[DrugName_2 == drug2_name_2 & Concentration_2 > 0]$Concentration_2
  ))
  dt_asym <- dt_average[
    !(DrugName == drug1_name_2 & Concentration > 0 &
        !Concentration %in% concs_d1[1:2]) &
      !(DrugName_2 == drug2_name_2 & Concentration_2 > 0 &
          !Concentration_2 %in% concs_d2[3:4])
  ]
  plt_7 <- plot_dose_response_combo_panel(dt_average = dt_asym,
                                          cl_name = cl_name_2)
  expect_is(plt_7, "gg")

  # scenario: CellLineName column is a factor
  dt_average_factor <- data.table::copy(dt_average)
  dt_average_factor[["CellLineName"]] <- factor(dt_average_factor[["CellLineName"]])
  plt_8 <- plot_dose_response_combo_panel(dt_average = dt_average_factor,
                                          cl_name = cl_name)
  expect_is(plt_8, "gg")
  expect_true(grepl(cl_name, plt_8[["labels"]][["title"]]))

  # scenario: cl_name passed as a factor should fail with a clear type error
  expect_error(plot_dose_response_combo_panel(dt_average = dt_average,
                                              cl_name = factor(cl_name)),
               "Assertion on 'cl_name' failed: Must be of type 'string', not 'factor'")
})

test_that("plot_dose_response_combo_panel handles RV-only cell line with GR request", {
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

  cl_name <- "cellline_BC"
  dt_rv_only <- dt_average[
    !(CellLineName == cl_name & normalization_type == "GR")
  ]

  result <- plot_dose_response_combo_panel(
    dt_average = dt_rv_only,
    cl_name = cl_name,
    normalization_type = "GR"
  )
  expect_null(result)
})

test_that("plot_dose_response_combo handles RV-only cell line with GR request", {
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

  cl_name <- "cellline_BC"
  drug1_name <- "drug_011"
  drug2_name <- "drug_021"
  dt_rv_only <- dt_average[
    !(CellLineName == cl_name & normalization_type == "GR")
  ]

  result <- plot_dose_response_combo(
    dt_average = dt_rv_only,
    drug1_name = drug1_name,
    drug2_name = drug2_name,
    cl_name = cl_name,
    normalization_type = "GR"
  )
  expect_null(result)
})

test_that(".get_combo_curves_colors works as expected", {
  json_path <- system.file(package = "gDRplots", "settings.json")
  s <- gDRutils::get_settings_from_json(json_path = json_path)
  ls_cur_p <- s$COMBO_CURVES_PALETTE

  ls_conc <- factor(c("0.001", "0.005", "0.01", "0.05", "1", "5"))
  res <- .get_combo_curves_colors(ls_conc)
  ls_col <- grDevices::colorRampPalette(ls_cur_p)(2 * NROW(ls_conc))
  expect_length(res, NROW(ls_conc))
  expect_named(res, levels(ls_conc))
  expect_true(all(res %in% ls_col))

  expect_error(.get_combo_curves_colors(c("0.001", "0.01", "1")),
               "Assertion on 'ls_conc_2' failed: Must be of type 'factor'")
})

# the labels of the concentration axes and of the response axis
combo_unit_average <- function(by_drug = NULL, unit = "uM", name = "combo_matrix") {
  se <- gDRutils::get_synthetic_data(name)[[combo_name]]
  get_unit_tables(se, "Averaged", unit = unit, by_drug = by_drug)$Averaged
}
# the table without the highest dose of drug 1 for one pair: drug 2 has more dose levels
without_top_dose <- function(dt, drug1, drug2, cl) {
  pair <- dt[DrugName == drug1 & DrugName_2 == drug2 & CellLineName == cl]
  dt[!(DrugName == drug1 & DrugName_2 == drug2 & CellLineName == cl & Concentration == max(pair[["Concentration"]]))]
}

test_that("plot_dose_response_combo labels each axis with the unit of its own drug", {
  drugs <- c("drug_011", "drug_021")
  cl_name <- "cellline_BC"
  dt_average <- combo_unit_average(by_drug = c(G00011 = "nM", G00021 = "pM"))
  dt_fewer <- without_top_dose(dt_average, drugs[1], drugs[2], cl_name)
  call_plot <- function(dt, ...) plot_dose_response_combo(dt, drugs[1], drugs[2], cl_name, ...)

  # drug 1 is on the x-axis and drug 2 in the legend
  plt <- call_plot(dt_average)
  expect_identical(plt[["labels"]][["x"]], "drug_011 [nM]")
  expect_identical(plt[["labels"]][["colour"]], "drug_021 [pM]")
  expect_identical(plt[["labels"]][["y"]], "GR")
  # the drug with more dose levels is moved to the x-axis, and its unit with it
  plt <- call_plot(dt_fewer)
  expect_identical(plt[["labels"]][["x"]], "drug_021 [pM]")
  expect_identical(plt[["labels"]][["colour"]], "drug_011 [nM]")

  # the unit columns change the labels only
  for (dt in list(dt_average, dt_fewer)) {
    expect_identical(ggplot2::ggplot_build(call_plot(dt))$data,
                     ggplot2::ggplot_build(call_plot(drop_unit_columns(dt)))$data)
  }

  # the unit of a drug that is stored in the table, not the one of its position
  dt_other <- combo_unit_average(by_drug = c(G00011 = "mg/mL", G00021 = "uM"))
  plt <- call_plot(dt_other)
  expect_identical(plt[["labels"]][["x"]], "drug_011 [mg/mL]")
  expect_identical(plt[["labels"]][["colour"]], "drug_021 [\U00B5M]")

  # the label of the response
  expect_identical(call_plot(dt_average, normalization_type = "RV",
                             experiment_type = combo_name)[["labels"]][["y"]], registry_label(combo_name, "RV"))
  expect_identical(call_plot(dt_average, experiment_type = combo_key)[["labels"]][["y"]],
                   registry_label(combo_name, "GR"))
  expect_warning(plt <- call_plot(dt_average, experiment_type = "no-such-type"), "not registered")
  expect_identical(plt[["labels"]][["y"]], "GR")
  expect_error(call_plot(dt_average, experiment_type = 1), "experiment_type")
})

test_that("plot_dose_response_combo plots micromolar for a table without unit columns, and refuses two units", {
  drugs <- c("drug_011", "drug_021")
  cl_name <- "cellline_BC"
  dt_average <- combo_unit_average(by_drug = c(G00011 = "nM", G00021 = "pM"))
  no_units <- drop_unit_columns(dt_average)

  local_units_warning_reset()
  cnd <- get_first_warning(plot_dose_response_combo(no_units, drugs[1], drugs[2], cl_name))
  expect_true(inherits(cnd, "gDRplots_units_assumed"))
  plt <- suppressWarnings(plot_dose_response_combo(no_units, drugs[1], drugs[2], cl_name))
  expect_identical(plt[["labels"]][["x"]], "drug_011 [\U00B5M]")
  expect_identical(plt[["labels"]][["colour"]], "drug_021 [\U00B5M]")
  expect_warning(plot_dose_response_combo(no_units, drugs[1], drugs[2], cl_name), NA)

  # a table with a drug in two units has no axis of one unit
  mixed <- data.table::copy(dt_average)
  pair <- mixed[["DrugName"]] == drugs[1] & mixed[["CellLineName"]] == cl_name
  mixed[pair & Concentration > 0.5, Concentration_unit := "uM"]
  expect_error(plot_dose_response_combo(mixed, drugs[1], drugs[2], cl_name), "convert_concentration")
  expect_error(plot_dose_response_combo(mixed, drugs[1], drugs[2], cl_name), class = "gDRplots_mixed_units")
  expect_error(plot_dose_response_combo_panel(mixed, cl_name, drugs), class = "gDRplots_mixed_units")
})

test_that("plot_dose_response_combo_panel labels the shared axis and the legend with the units", {
  cl_name <- "cellline_IB"
  d_names <- c("drug_001", "drug_002")
  by_drug <- c(G00001 = "nM", G00002 = "uM", G00021 = "pM", G00026 = "pM", G00031 = "mM")
  dt_average <- combo_unit_average(by_drug = by_drug)
  call_plot <- function(dt, ...) plot_dose_response_combo_panel(dt, cl_name, d_names, ...)

  # the drugs on the x-axes, and the co-treatment drugs in the legend: each unit once
  plt <- call_plot(dt_average)
  expect_identical(plt[["labels"]][["x"]], "Concentration [nM, \U00B5M]")
  expect_identical(plt[["labels"]][["colour"]], "Co-treatment [mM, pM]")
  expect_identical(plt[["labels"]][["y"]], "GR")

  # the drug with more dose levels is on the x-axis of its pair: the pair of drug_001 and drug_021 is moved
  dt_fewer <- without_top_dose(dt_average, "drug_001", "drug_021", cl_name)
  plt <- call_plot(dt_fewer)
  expect_identical(plt[["labels"]][["x"]], "Concentration [nM, pM, \U00B5M]")
  expect_identical(plt[["labels"]][["colour"]], "Co-treatment [mM, nM, pM]")

  # one drug of the panel
  plt <- plot_dose_response_combo_panel(dt_average, cl_name, "drug_002")
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_identical(plt[["labels"]][["colour"]], "Co-treatment [mM, pM]")

  # the label of the response, and the curves that are the same with and without the unit columns
  expect_identical(call_plot(dt_average, experiment_type = combo_name)[["labels"]][["y"]],
                   registry_label(combo_name, "GR"))
  expect_identical(ggplot2::ggplot_build(call_plot(dt_fewer))$data,
                   ggplot2::ggplot_build(call_plot(drop_unit_columns(dt_fewer)))$data)
  expect_warning(plt <- call_plot(dt_average, experiment_type = "no-such-type"), "not registered")
  expect_error(call_plot(dt_average, experiment_type = 1), "experiment_type")

  # a table without the unit columns is plotted in micromolar
  plt <- call_plot(drop_unit_columns(dt_average))
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_identical(plt[["labels"]][["colour"]], "Co-treatment [\U00B5M]")
})
