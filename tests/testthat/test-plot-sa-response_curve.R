context("Test dose-response sa")

test_that("plot_dose_response_sa works as expected", {
  cellline_name <- gDRutils::get_env_identifiers("cellline_name")
  drug_name <- gDRutils::get_env_identifiers("drug_name")

  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]

  group_var <- cellline_name
  selected_drug <- "drug_002"
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

  plt_1 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                 dt_average = dt_average,
                                 selection_name = selected_drug,
                                 group_var = group_var) # defaul
  expect_is(plt_1, "gg")
  expect_equal(plt_1[["labels"]][["y"]], "GR")
  expect_true(grepl(selected_drug, plt_1[["labels"]][["title"]]))
  expect_length(plt_1[["layers"]], 4)
  expect_equal(ggplot2::get_guide_data(plt_1, "colour")[[".label"]],
               unique(dt_average[[group_var]]))

  normalization_type <- "RV"
  plt_2 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                 dt_average = dt_average,
                                 selection_name = selected_drug,
                                 group_var = group_var,
                                 normalization_type = normalization_type,
                                 colors_vec = rainbow(NROW(unique(dt_metrics[[group_var]]))))
  expect_is(plt_2, "gg")
  expect_equal(plt_2[["labels"]][["y"]], normalization_type)
  expect_length(unique(ggplot2::ggplot_build(plt_2)$data[[3]][["colour"]]),
                NROW(unique(dt_metrics[[group_var]])))

  subset_celline <- c("cellline_BA", "cellline_CA")
  # lack of data for curve and small number of conc poin
  dt_metrics_lack <- data.table::copy(dt_metrics)
  dt_metrics_lack[CellLineName %in% subset_celline, c("ec50", "x_inf", "x_0", "h", "r2")] <- NA
  dt_average_lack <-
    data.table::copy(dt_average)[Concentration %in% unique(dt_average$Concentration)[1:2], ]
  sel_grp_names <- c(subset_celline, "cellline_KB")

  plt_3 <- plot_dose_response_sa(dt_metrics = dt_metrics_lack,
                                 dt_average = dt_average,
                                 selection_name = selected_drug,
                                 group_names = sel_grp_names,
                                 group_var = group_var)
  expect_is(plt_3, "gg")
  expect_equal(plt_3[["labels"]][["y"]], "GR")
  expect_length(plt_3[["layers"]], 4)
  expect_equal(names(plt_3[["guides"]][["guides"]]), "colour")
  expect_equal(sort(ggplot2::get_guide_data(plt_3, "colour")[[".label"]]), sort(sel_grp_names))
  expect_length(unique(ggplot2::ggplot_build(plt_3)$data[[4]]$colour), 1) # curve data only for 1 cell line

  # scenario: lack of metric data at all -> plot only observation
  expect_warning(
    plt_4 <- plot_dose_response_sa(dt_metrics = dt_metrics[normalization_type == "RV", ],
                                   dt_average = dt_average,
                                   selection_name = selected_drug,
                                   group_var = group_var),
    class = "gDRplots_normalization_absent"
  )
  expect_is(plt_4, "gg")
  expect_equal(plt_4[["labels"]][["y"]], "GR")
  expect_true(any(grepl("Concentration", plt_4[["labels"]][["x"]])))
  expect_length(plt_4[["layers"]], 3)
  expect_length(ggplot2::ggplot_build(plt_4)[["data"]], 3) # lack of fit lines

  # scenario: plot by drugs
  group_var <- drug_name
  selected_celline <- "cellline_BA"
  normalization_type <- "RV"
  ls_col <- c("#5F9EA0", "#FFA500", "#00008B")

  plt_5 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                 dt_average = dt_average,
                                 selection_name = selected_celline,
                                 group_var = group_var,
                                 normalization_type = normalization_type,
                                 colors_vec = ls_col,
                                 plot_fit_flag = FALSE)
  expect_is(plt_5, "gg")
  expect_equal(plt_5[["labels"]][["y"]], normalization_type)
  expect_true(grepl(selected_celline, plt_5[["labels"]][["title"]]))
  expect_length(plt_5[["layers"]], 3) # lack of fit lines
  expect_length(ggplot2::ggplot_build(plt_5)[["data"]], 3) # lack of fit lines
  expect_true(all(ls_col[c(1, 3)] %in% unique(ggplot2::ggplot_build(plt_5)$data[[3]][["colour"]])))

  # scenario: lack of metric data for selected `group_names`
  drug_name_subset <- c("drug_002", "drug_003", "drug_004", "drug_005", "drug_006")
  dt_metrics_lack <- data.table::copy(dt_metrics)[DrugName %in% drug_name_subset]
  drug_name_vec <- c("drug_005", "drug_006", "drug_007", "drug_008", "drug_009", "drug_010")

  plt_6 <- plot_dose_response_sa(dt_metrics = dt_metrics_lack,
                                 dt_average = dt_average,
                                 selection_name = selected_celline,
                                 group_var = group_var,
                                 group_names = drug_name_vec,
                                 normalization_type = normalization_type)
  expect_is(plt_6, "gg")
  expect_length(plt_6[["layers"]], 4)
  expect_equal(NROW(unique(ggplot2::ggplot_build(plt_6)[["data"]][[3]][["colour"]])),
               NROW(drug_name_vec))  # avg
  expect_equal(NROW(unique(ggplot2::ggplot_build(plt_6)[["data"]][[4]][["colour"]])),
               NROW(intersect(drug_name_subset, drug_name_vec))) # metric

  # scenario: lack of averaged data for selected `group_names`
  drug_name_subset <- c("drug_002", "drug_003", "drug_004", "drug_005", "drug_006")
  dt_average_lack <- data.table::copy(dt_average)[get(drug_name) %in% drug_name_subset]
  drug_name_vec <- c("drug_005", "drug_006", "drug_007", "drug_008", "drug_009", "drug_010")

  plt_7 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                 dt_average = dt_average_lack,
                                 selection_name = selected_celline,
                                 group_var = group_var,
                                 group_names = drug_name_vec,
                                 normalization_type = normalization_type)
  expect_is(plt_7, "gg")
  expect_length(plt_7[["layers"]], 4)
  expect_equal(NROW(unique(ggplot2::ggplot_build(plt_7)[["data"]][[3]][["colour"]])),
               NROW(intersect(drug_name_subset, drug_name_vec))) # avg
  expect_equal(NROW(unique(ggplot2::ggplot_build(plt_7)[["data"]][[4]][["colour"]])),
               NROW(drug_name_vec)) # metric

  # scenario: one drug is not available in data - plot for drugs
  plt_8 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                 dt_average = dt_average,
                                 selection_name = selected_celline,
                                 group_var = group_var,
                                 group_names = c(drug_name_vec, "drug_xx"))
  expect_is(plt_8, "gg")
  expect_equal(ggplot2::get_guide_data(plt_8, "colour")[[".label"]],
               drug_name_vec) # legend is present without "drug_xx"

  # scenario: NA in concentration column -> only fitted curve
  dt_average_NA <- data.table::copy(dt_average)
  dt_average_NA[["Concentration"]] <- NA

  plt_9 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                 dt_average = dt_average_NA,
                                 selection_name = selected_celline,
                                 group_var = group_var)
  expect_is(plt_9, "gg")
  expect_equal(plt_9[["labels"]][["y"]], "GR")
  expect_true(any(grepl("Concentration", plt_9[["labels"]][["x"]])))
  expect_true(grepl(selected_celline, plt_9[["labels"]][["title"]]))
  expect_length(ggplot2::ggplot_build(plt_9)$data[[1]], 7)
  expect_equal(ggplot2::get_guide_data(plt_9, "colour")[[".label"]],
               sort(unique(dt_metrics[["DrugName"]])))

  # scenario: values for drug are NAs for selected cell line
  dt_metrics_NA <- data.table::copy(dt_metrics)
  ls_col_met <- intersect(names(dt_metrics_NA), gDRutils::get_header("response_metrics"))
  dt_metrics_NA[get(cellline_name) == selected_celline, (ls_col_met) := NA]

  dt_average_NA <- data.table::copy(dt_average)
  ls_col_avg <- intersect(names(dt_average_NA), gDRutils::get_header("averaged_results"))
  dt_average_NA[get(cellline_name) == selected_celline, (ls_col_avg) := NA]

  plt_10 <- plot_dose_response_sa(dt_metrics = dt_metrics_NA,
                                  dt_average = dt_average_NA,
                                  selection_name = selected_celline,
                                  group_var = group_var,
                                  group_names = drug_name_vec)
  expect_is(plt_10, "gg")
  expect_equal(plt_10[["labels"]][["y"]], "GR")
  expect_true(any(grepl("Concentration", plt_10[["labels"]][["x"]])))
  expect_true(grepl(selected_celline, plt_10[["labels"]][["title"]]))
  expect_length(ggplot2::ggplot_build(plt_10)$data[[1]], 0) # no data at al

  # scenario: there is no data in metrics for selected cell line -> plot only observations
  dt_metrics_miss <- data.table::copy(dt_metrics)
  dt_metrics_miss <- dt_metrics_miss[get(cellline_name) != selected_celline, ]

  plt_11 <- plot_dose_response_sa(dt_metrics = dt_metrics_miss,
                                  dt_average = dt_average,
                                  selection_name = selected_celline,
                                  group_var = group_var,
                                  group_names = drug_name_vec)

  expect_is(plt_11, "gg")
  expect_true(grepl(selected_celline, plt_11[["labels"]][["title"]]))
  expect_length(ggplot2::ggplot_build(plt_11)$data[[1]], 7)

  # scenario: there is no data in average for selected cell line -> only fiited curve
  dt_average_miss <- data.table::copy(dt_average)
  dt_average_miss <- dt_average_miss[get(cellline_name) != selected_celline, ]

  plt_12 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                  dt_average = dt_average_miss,
                                  selection_name = selected_celline,
                                  group_var = group_var,
                                  group_names = drug_name_vec)
  expect_is(plt_12, "gg")
  expect_true(grepl(selected_celline, plt_12[["labels"]][["title"]]))
  expect_length(ggplot2::ggplot_build(plt_12)$data[[1]], 7) # no data at all
  expect_equal(ggplot2::get_guide_data(plt_12, "colour")[[".label"]],
               drug_name_vec)

  # scenario: there is no data in metrics and average for selected cell line
  plt_13 <- plot_dose_response_sa(dt_metrics = dt_metrics_miss,
                                  dt_average = dt_average_miss,
                                  selection_name = selected_celline,
                                  group_var = group_var,
                                  group_names = drug_name_vec)

  expect_is(plt_13, "gg")
  expect_equal(plt_13[["labels"]][["title"]], selected_celline)
  expect_length(ggplot2::ggplot_build(plt_13)$data[[1]], 0) # no data at all

  # scenario: there is no data in average for selected cell line and maxlog10Concentration is NA
  dt_metrics_no_maxconc <- data.table::copy(dt_metrics)
  dt_metrics_no_maxconc[["maxlog10Concentration"]] <- NA
  plt_14 <- plot_dose_response_sa(dt_metrics = dt_metrics_no_maxconc,
                                  dt_average = dt_average_miss,
                                  selection_name = selected_celline,
                                  group_var = group_var,
                                  group_names = drug_name_vec)
  expect_is(plt_14, "gg")
  expect_true(grepl(selected_celline, plt_14[["labels"]][["title"]]))
  expect_length(ggplot2::ggplot_build(plt_14)$data[[1]], 7) # no data at all
  expect_equal(ggplot2::get_guide_data(plt_12, "colour")[[".label"]],
               drug_name_vec)
  expect_equal(ggplot2::get_panel_scales(plt_14)$x$range$range,
               c(-3.5, 2.0))

  # scenario: fitted curve has bigger y-range than avg points
  drug_nm <- "drug_0A"
  cl_nm <- "cl_14"
  tab_met <- data.table::data.table(
    xc50 = c(2.688, 3.755),
    x_inf = c(0, -1),
    x_0 = c(1, 1),
    ec50 = c(2.688, 5.016),
    h = c(5.000, 3.794),
    normalization_type = c("RV", "GR")
  )
  tab_met$DrugName <- drug_nm
  tab_met$Gnumber <- "G0012"
  tab_met$CellLineName <- cl_nm
  tab_met$clid <- "CLXX"

  tab_avg <- data.table::data.table(
    x = c(0.971, 0.989, 0.961, 0.985, 0.834, 0.933, 0.846, 0.938, 1,
          1, 1.012, 1.004, 0.884, 0.954, 0.926, 0.971, 0.026, 0.006),
    normalization_type = rep(c("RV", "GR"), 9),
    Concentration = rep(c(0.0008, 0.0023, 0.0069, 0.0206, 0.0617,
                          0.1852, 0.5556, 1.6667, 5.0000), each = 2)
  )
  tab_avg$DrugName <- drug_nm
  tab_avg$CellLineName <- cl_nm

  conc_range <- range(tab_avg[normalization_type == "GR", ]$Concentration)
  sel_conc <- 10 ^ (seq(conc_range[1], conc_range[2], 0.05))
  sel_metrics <- tab_met[normalization_type == "GR", ]
  fitted_range <- range(gDRutils::predict_efficacy_from_conc(sel_conc,
                                                             sel_metrics$x_inf,
                                                             sel_metrics$x_0,
                                                             sel_metrics$ec50,
                                                             sel_metrics$h))

  plt_15 <- plot_dose_response_sa(dt_metrics = tab_met,
                                  dt_average = tab_avg,
                                  selection_name = "drug_0A",
                                  group_var = cellline_name,
                                  group_names = "cl_14",
                                  normalization_type = "GR")
  expect_is(plt_15, "gg")
  expect_true(grepl(drug_nm, plt_15[["labels"]][["title"]]))
  plot_range <- range(as.numeric(ggplot2::get_panel_scales(plt_15)$y$get_labels()))
  expect_true(all(data.table::between(fitted_range, plot_range[1], plot_range[2])))

  # scenario: only metric data are available
  plt_16 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                  dt_average = NULL,
                                  selection_name = selected_drug,
                                  group_var = cellline_name) # defaul
  expect_is(plt_16, "gg")
  expect_equal(plt_16[["labels"]][["y"]], "GR")
  expect_true(grepl(selected_drug, plt_16[["labels"]][["title"]]))
  expect_length(plt_16[["layers"]], 3)
  expect_equal(ggplot2::get_guide_data(plt_16, "colour")[[".label"]],
               unique(dt_metrics[[cellline_name]]))

  # scenario: only metric data are available
  expect_warning(
    plt_17 <- plot_dose_response_sa(dt_metrics = dt_metrics[normalization_type == "RV", ],
                                    dt_average = dt_average,
                                    selection_name = selected_drug,
                                    group_var = cellline_name),
    class = "gDRplots_normalization_absent"
  ) # defaul
  expect_is(plt_17, "gg")
  expect_equal(plt_17[["labels"]][["y"]], "GR")
  expect_true(grepl(selected_drug, plt_17[["labels"]][["title"]]))
  expect_length(plt_17[["layers"]], 3)
  expect_equal(ggplot2::get_guide_data(plt_17, "colour")[[".label"]],
               unique(dt_average[[cellline_name]]))

  # scenario: point under 0.5
  dt_avg_short <- dt_average[Concentration > 0.01]
  plt_18 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                  dt_average = dt_avg_short,
                                  selection_name = selected_drug,
                                  group_var = "CellLineName",
                                  group_names = "cellline_BA",
                                  plot_fit_flag = FALSE)
  expect_is(plt_18, "gg")
  expect_equal(plt_18[["labels"]][["y"]], "GR")
  expect_true(all(
    (1 %in% as.numeric(ggplot2::get_panel_scales(plt_18)$y$get_labels())),
    (plt_18$coordinates$limits$y[1] < 1 && 1 < plt_18$coordinates$limits$y[2])
  ))

  # scenario: colors_vec resolved by name, not position, under a mixed group_names order
  mixed_group_names <- c("cellline_KB", "cellline_BA", "cellline_CA")
  mixed_colors <- c("red", "blue", "green")
  order <-
    unique(dt_metrics[["CellLineName"]])[unique(dt_metrics[["CellLineName"]]) %in% mixed_group_names]
  expected_colors <- stats::setNames(mixed_colors, mixed_group_names)[order]

  plt_19 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                  dt_average = dt_average,
                                  selection_name = selected_drug,
                                  group_var = cellline_name,
                                  group_names = mixed_group_names,
                                  colors_vec = mixed_colors)

  expect_is(plt_19, "gg")
  expect_equal(ggplot2::get_guide_data(plt_19, "colour")$colour, unname(expected_colors))
  expect_equal(ggplot2::get_guide_data(plt_19, "colour")$`.label`, names(expected_colors))

  plt_20 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                  dt_average = dt_average,
                                  selection_name = selected_drug,
                                  group_var = cellline_name,
                                  group_names = mixed_group_names,
                                  colors_vec = mixed_colors[1:2])

  expect_is(plt_20, "gg")
  expect_true(all(mixed_colors[1:2] %in% ggplot2::get_guide_data(plt_20, "colour")$colour))
  expect_equal(ggplot2::get_guide_data(plt_20, "colour")$`.label`, names(expected_colors))

  named_col_vec <- mixed_colors
  names(named_col_vec) <- sort(mixed_group_names)
  plt_21 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                  dt_average = dt_average,
                                  selection_name = selected_drug,
                                  group_var = cellline_name,
                                  group_names = mixed_group_names,
                                  colors_vec = named_col_vec)
  expect_is(plt_21, "gg")
  expect_true(all(named_col_vec %in% ggplot2::get_guide_data(plt_21, "colour")$colour))
  expect_equal(ggplot2::get_guide_data(plt_21, "colour")$`.label`, names(named_col_vec))

  part_named_col_vec <- named_col_vec
  names(part_named_col_vec)[3] <- NA
  expect_warning({
    plt_22 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                    dt_average = dt_average,
                                    selection_name = selected_drug,
                                    group_var = cellline_name,
                                    group_names = mixed_group_names,
                                    colors_vec = part_named_col_vec)
  }, "'colors_vec' has some, but not all, elements named")
  expect_is(plt_22, "gg")
  expect_true(all(part_named_col_vec %in% ggplot2::get_guide_data(plt_22, "colour")$colour))
  expect_true(all(mixed_group_names %in% ggplot2::get_guide_data(plt_22, "colour")$`.label`))

  part_named_col_vec_2 <- named_col_vec
  names(part_named_col_vec_2)[3] <- ""
  expect_warning({
    plt_23 <- plot_dose_response_sa(dt_metrics = dt_metrics,
                                    dt_average = dt_average,
                                    selection_name = selected_drug,
                                    group_var = cellline_name,
                                    group_names = mixed_group_names,
                                    colors_vec = part_named_col_vec_2)
  }, "'colors_vec' has some, but not all, elements named")
  expect_is(plt_23, "gg")
  expect_true(all(part_named_col_vec_2 %in% ggplot2::get_guide_data(plt_23, "colour")$colour))
  expect_true(all(mixed_group_names %in% ggplot2::get_guide_data(plt_23, "colour")$`.label`))

  # testing assertion
  expect_error(plot_dose_response_sa(dt_metrics = as.list(dt_metrics),
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = group_var),
               "Assertion on 'dt_metrics' failed: Must be a data.table")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = c("cl_1", "cl_2")),
               "Assertion on 'selection_name' failed: Must have length 1.")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = "str"),
               "Assertion on 'group_var' failed: Must be element of set")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = group_var,
                                     group_names = 1:3),
               "Assertion on 'group_names' failed: Must be of type 'character'")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = group_var,
                                     normalization_type = "str"),
               "is not declared by the experiment type")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = group_var,
                                     colors_vec = 1:10),
               "Assertion on 'colors_vec' failed: Must be of type 'character'")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = group_var,
                                     plot_averaged_flag = "str"),
               "Assertion on 'plot_averaged_flag' failed: Must be of type 'logical flag'")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = group_var,
                                     plot_fit_flag = NULL),
               "Assertion on 'plot_fit_flag' failed: Must be of type 'logical flag'")
  expect_error(plot_dose_response_sa(dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     selection_name = selected_celline,
                                     group_var = group_var,
                                     fit_source = 1),
               "Assertion on 'fit_source' failed: Must be of type 'string'")
})

  test_that("plot_dose_response_sa_by_CLs works as expected", {
    cellline_name <- gDRutils::get_env_identifiers("cellline_name")
    drug_name <- gDRutils::get_env_identifiers("drug_name")

    mae <- gDRutils::get_synthetic_data("small")
    se <- mae[[gDRutils::get_supported_experiments("sa")]]
    dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
    dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

    cellline_name_vec <- unique(dt_metrics[[cellline_name]])[2:5]
    drug_name_vec <- unique(dt_metrics[[drug_name]])[5:7]

    plts_1 <- plot_dose_response_sa_by_CLs(dt_metrics = dt_metrics,
                                           dt_average = dt_average)
    expect_is(plts_1, "list")
    expect_equal(names(plts_1), unique(dt_metrics[[drug_name]]))
    expect_true(all(vapply(names(plts_1),
                           function(nm) grepl(nm, plts_1[[nm]][["labels"]][["title"]]), logical(1))))

    normalization_type <- "RV"
    plts_2 <- plot_dose_response_sa_by_CLs(dt_metrics = dt_metrics,
                                           dt_average = dt_average,
                                           cellline_name_vec = cellline_name_vec,
                                           drug_name_vec = drug_name_vec,
                                           normalization_type = normalization_type,
                                           colors_vec = c("#00008B", "#FF6347", "#4CBB17"))
    expect_is(plts_2, "list")
    plotted_ <- intersect(drug_name_vec, unique(dt_metrics[[drug_name]]))
    expect_equal(names(plts_2), plotted_)
    expect_true(all(vapply(seq_along(plts_2),
                           function(i) grepl(normalization_type, plts_2[[i]]$labels$y), logical(1))))
    expect_true(all(vapply(names(plts_2),
                           function(nm) grepl(nm, plts_2[[nm]][["labels"]][["title"]]), logical(1))))


    # scenario: selected cell line is not available in data
    cellline_name_vec_2 <- c(cellline_name_vec, "cellline_XX")
    drug_name_vec_2 <- c(drug_name_vec, "drug_100")

    plts_3 <- plot_dose_response_sa_by_CLs(dt_metrics = dt_metrics,
                                           dt_average = dt_average,
                                           cellline_name_vec = cellline_name_vec_2,
                                           drug_name_vec = drug_name_vec_2)
    expect_is(plts_3, "list")
    plotted_ <- intersect(drug_name_vec_2, unique(dt_metrics[[drug_name]]))
    expect_equal(names(plts_3), plotted_)
    plotted <- intersect(cellline_name_vec_2, unique(dt_metrics[[cellline_name]])) # only available
    expect_true(all(vapply(seq_along(plts_3),
                           function(i) all(plts_3[[i]]$plot_env$group_names == plotted), logical(1))))

    # scenario: values for selected drug are NAs
    dt_metrics_NA <- data.table::copy(dt_metrics)
    ls_col_met <- intersect(names(dt_metrics_NA), gDRutils::get_header("response_metrics"))
    dt_metrics_NA[get(drug_name) == drug_name_vec[1], (ls_col_met) := NA]

    dt_average_NA <- data.table::copy(dt_average)
    ls_col_avg <- intersect(names(dt_average_NA), gDRutils::get_header("averaged_results"))
    dt_average_NA[get(drug_name) == drug_name_vec[1], (ls_col_avg) := NA]

    plts_4 <- plot_dose_response_sa_by_CLs(dt_metrics = dt_metrics_NA,
                                           dt_average = dt_average_NA,
                                           cellline_name_vec = cellline_name_vec,
                                           drug_name_vec = drug_name_vec)
    expect_is(plts_4, "list")
    expect_equal(names(plts_4), drug_name_vec)
    expect_length(unique(ggplot2::ggplot_build(plts_4[[drug_name_vec[2]]])[["data"]][[3]][["colour"]]),
                  NROW(cellline_name_vec))
    expect_length(ggplot2::ggplot_build(plts_4[[drug_name_vec[1]]])[["data"]][[1]], 0) # no data for 1st drug
    expect_equal(ggplot2::get_guide_data(plts_4[[drug_name_vec[2]]], "colour")[[".label"]],
                 cellline_name_vec) # legend is presen
  })

  test_that("plot_dose_response_sa_by_drugs works as expected", {
    cellline_name <- gDRutils::get_env_identifiers("cellline_name")
    clid <- gDRutils::get_env_identifiers("cellline")
    drug_name <- gDRutils::get_env_identifiers("drug_name")

    mae <- gDRutils::get_synthetic_data("small")
    se <- mae[[gDRutils::get_supported_experiments("sa")]]
    dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
    dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

    cellline_name_vec <- unique(dt_metrics[[cellline_name]])[2:5]
    drug_name_vec <- unique(dt_metrics[[drug_name]])[5:7]

    plts_1 <- plot_dose_response_sa_by_drugs(dt_metrics = dt_metrics,
                                             dt_average = dt_average)
    expect_is(plts_1, "list")
    expect_equal(names(plts_1), unique(dt_metrics[[cellline_name]]))
    expect_true(all(vapply(names(plts_1),
                           function(nm) grepl(nm, plts_1[[nm]][["labels"]][["title"]]), logical(1))))

    normalization_type <- "RV"
    plts_2 <- plot_dose_response_sa_by_drugs(dt_metrics = dt_metrics,
                                             dt_average = dt_average,
                                             cellline_name_vec = cellline_name_vec,
                                             drug_name_vec = drug_name_vec,
                                             normalization_type = normalization_type,
                                             colors_vec = c("#00008B", "#FF6347", "#4CBB17"))
    expect_is(plts_2, "list")
    plotted_ <- intersect(cellline_name_vec, unique(dt_metrics[[cellline_name]]))
    expect_equal(names(plts_2), plotted_)
    expect_true(all(vapply(seq_along(plts_2),
                           function(i) grepl(normalization_type, plts_2[[i]]$labels$y), logical(1))))
    expect_true(all(vapply(names(plts_2),
                           function(nm) grepl(nm, plts_2[[nm]][["labels"]][["title"]]), logical(1))))

    cellline_name_vec_2 <- c(cellline_name_vec, "cellline_XX")
    drug_name_vec_2 <- c(drug_name_vec, "drug_100")

    plts_3 <- plot_dose_response_sa_by_drugs(dt_metrics = dt_metrics,
                                             dt_average = dt_average,
                                             cellline_name_vec = cellline_name_vec_2,
                                             drug_name_vec = drug_name_vec_2)
    expect_is(plts_3, "list")
    plotted_ <- intersect(cellline_name_vec_2, unique(dt_metrics[[cellline_name]]))
    expect_equal(names(plts_3), plotted_)
    plotted <- intersect(drug_name_vec_2, unique(dt_metrics[[drug_name]]))
    expect_true(all(vapply(seq_along(plts_3),
                           function(i) all(plts_3[[i]]$plot_env$group_names == plotted), logical(1))))

    # scenario: values for selected cell line are NAs
    dt_metrics_NA <- data.table::copy(dt_metrics)
    ls_col_met <- intersect(names(dt_metrics_NA), gDRutils::get_header("response_metrics"))
    dt_metrics_NA[get(cellline_name) == cellline_name_vec[1], (ls_col_met) := NA]

    dt_average_NA <- data.table::copy(dt_average)
    ls_col_avg <- intersect(names(dt_average_NA), gDRutils::get_header("averaged_results"))
    dt_average_NA[get(cellline_name) == cellline_name_vec[1], (ls_col_avg) := NA]

    plts_4 <- plot_dose_response_sa_by_drugs(dt_metrics = dt_metrics_NA,
                                             dt_average = dt_average_NA,
                                             cellline_name_vec = cellline_name_vec,
                                             drug_name_vec = drug_name_vec)
    expect_is(plts_4, "list")
    expect_equal(names(plts_4), cellline_name_vec)
    expect_length(unique(ggplot2::ggplot_build(plts_4[[cellline_name_vec[2]]])[["data"]][[3]][["colour"]]),
                  NROW(drug_name_vec))
    expect_length(ggplot2::ggplot_build(plts_4[[cellline_name_vec[1]]])[["data"]][[1]], 0) # no data for 1st cell line
    expect_equal(ggplot2::get_guide_data(plts_4[[cellline_name_vec[2]]], "colour")[[".label"]],
                 drug_name_vec) # legend is presen
  })

  test_that("plot_dose_response_sa_qc works as expected", {
    mae <- gDRutils::get_synthetic_data("small")
    se <- mae[[gDRutils::get_supported_experiments("sa")]]

    dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
    dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
    cl_name <- "cellline_BA"
    d_name <- "drug_002"

    plt_1 <- plot_dose_response_sa_qc(dt_metrics = dt_metrics,
                                      dt_average = dt_average,
                                      cl_name = cl_name,
                                      d_name = d_name)
    expect_is(plt_1, "gg")
    expect_equal(plt_1[["labels"]][["y"]], "GR")
    expect_true(grepl(cl_name, plt_1[["labels"]][["title"]]))
    expect_true(grepl(d_name, plt_1[["labels"]][["colour"]]))
    expect_length(plt_1[["layers"]], 5)

    normalization_type <- "RV"
    plt_2 <- plot_dose_response_sa_qc(dt_metrics = dt_metrics,
                                      dt_average = dt_average,
                                      cl_name = cl_name,
                                      d_name = d_name,
                                      normalization_type = normalization_type)
    expect_is(plt_2, "gg")
    expect_equal(plt_2[["labels"]][["y"]], normalization_type)

    # lack of data in dt_metrics
    dt_metrics_na <- data.table::copy(dt_metrics)
    dt_metrics_na$x_inf <- NA
    plt_3 <- plot_dose_response_sa_qc(dt_metrics = dt_metrics_na,
                                      dt_average = dt_average,
                                      cl_name = cl_name,
                                      d_name = d_name)
    expect_is(plt_3, "gg")
    expect_length(ggplot2::ggplot_build(plt_3)$data[[2]], 0) # no "Fitted Curve"

    # one concentration
    plt_4 <- plot_dose_response_sa_qc(dt_metrics = dt_metrics,
                                      dt_average = dt_average[Concentration == 10, ],
                                      cl_name = cl_name,
                                      d_name = d_name)
    expect_is(plt_4, "gg")
    expect_length(ggplot2::ggplot_build(plt_4)$data[[2]], 0) # no "Fitted Curve"

    # empty plo
    expect_warning(
      plt_5 <- plot_dose_response_sa_qc(dt_metrics = dt_metrics[normalization_type == "RV", ],
                                        dt_average = dt_average[normalization_type == "RV", ],
                                        cl_name = cl_name,
                                        d_name = d_name),
      class = "gDRplots_normalization_absent"
    )
    expect_is(plt_5, "gg")
    expect_equal(plt_5[["labels"]][["y"]], "GR")
    expect_true(grepl(cl_name, plt_5[["labels"]][["title"]]))
    expect_true(any(grepl("Concentration", plt_5[["labels"]][["x"]])))
    expect_length(ggplot2::ggplot_build(plt_5)[["data"]][[1]], 0)

    # scenario: CellLineName/DrugName columns are factors
    dt_metrics_factor <- data.table::copy(dt_metrics)
    dt_metrics_factor[["CellLineName"]] <- factor(dt_metrics_factor[["CellLineName"]])
    dt_metrics_factor[["DrugName"]] <- factor(dt_metrics_factor[["DrugName"]])
    dt_average_factor <- data.table::copy(dt_average)
    dt_average_factor[["CellLineName"]] <- factor(dt_average_factor[["CellLineName"]])
    dt_average_factor[["DrugName"]] <- factor(dt_average_factor[["DrugName"]])
    plt_6 <- plot_dose_response_sa_qc(dt_metrics = dt_metrics_factor,
                                      dt_average = dt_average_factor,
                                      cl_name = cl_name,
                                      d_name = d_name)
    expect_is(plt_6, "gg")
    expect_true(grepl(cl_name, plt_6[["labels"]][["title"]]))
  })

  test_that("plot_dose_response_sa_qc_panel works as expected", {
    cellline_name <- gDRutils::get_env_identifiers("cellline_name")
    drug_name <- gDRutils::get_env_identifiers("drug_name")

    mae <- gDRutils::get_synthetic_data("small")
    se <- mae[[gDRutils::get_supported_experiments("sa")]]

    dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
    dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
    cl_name <- "cellline_BA"
    d_names <- c("drug_002", "drug_003", "drug_004")

    plt_1 <- plot_dose_response_sa_qc_panel(dt_metrics = dt_metrics,
                                            dt_average = dt_average,
                                            cl_name = cl_name)
    expect_is(plt_1, "gg")
    expect_length(plt_1[["layers"]], 4)
    expect_true(grepl(cl_name, plt_1[["labels"]][["title"]]))
    expect_true(grepl("GR", plt_1[["labels"]][["y"]]))

    normalization_type <- "RV"
    plt_2 <- plot_dose_response_sa_qc_panel(dt_metrics = dt_metrics,
                                            dt_average = dt_average,
                                            cl_name = cl_name,
                                            d_names = d_names,
                                            normalization_type = normalization_type)
    expect_is(plt_2, "gg")
    expect_true(grepl(normalization_type, plt_2[["labels"]][["y"]]))

    ls_drug <- c(d_names, "drug_YY")
    no_comb_err <- NROW(unique(
      dt_average[get(drug_name) %in% ls_drug & get(cellline_name) == cl_name, c(cellline_name, drug_name), with = FALSE]
    ))
    plt_3 <- plot_dose_response_sa_qc_panel(dt_metrics = dt_metrics,
                                            dt_average = dt_average,
                                            cl_name = cl_name,
                                            d_names = ls_drug)
    expect_is(plt_3, "gg")
    expect_equal(plt_3[["labels"]][["y"]], "GR")
    expect_equal(NROW(ggplot2::ggplot_build(plt_3)$data[[1]]), 2 * no_comb_err)

    dt_metrics_na <- data.table::copy(dt_metrics)
    dt_metrics_na[DrugName == "drug_002"]$x_0 <- NA
    no_curve <- NROW(unique(stats::na.omit(dt_metrics_na[DrugName %in% d_names])[["DrugName"]]))
    plt_4 <- plot_dose_response_sa_qc_panel(dt_metrics = dt_metrics_na,
                                            dt_average = dt_average,
                                            cl_name = cl_name,
                                            d_names = d_names)
    expect_is(plt_4, "gg")
    expect_equal(plt_4[["labels"]][["y"]], "GR")
    expect_equal(NROW(unique(ggplot2::ggplot_build(plt_4)$data[[2]]["PANEL"])), no_curve)

    plt_5 <- plot_dose_response_sa_qc_panel(dt_metrics = dt_metrics,
                                            dt_average = dt_average[Concentration == 10, ],
                                            cl_name = cl_name,
                                            d_names = d_names)
    expect_is(plt_5, "gg")
    expect_length(ggplot2::ggplot_build(plt_5)$data[[2]], 0) # no "Fitted Curve"

    dt_average_na <- data.table::copy(dt_average)
    dt_average_na <- dt_average_na[DrugName %in% d_names[1:2] |
                                     (DrugName == d_names[3] & Concentration == 10)]
    no_curve <- NROW(dt_average_na[, data.table::uniqueN(Concentration), by = DrugName][V1 > 1])
    plt_6 <- plot_dose_response_sa_qc_panel(dt_metrics = dt_metrics,
                                            dt_average = dt_average_na,
                                            cl_name = cl_name,
                                            d_names = d_names)
    expect_is(plt_6, "gg")
    expect_equal(NROW(unique(ggplot2::ggplot_build(plt_6)$data[[2]]["PANEL"])), no_curve)

    # scenario: CellLineName column is a factor
    dt_metrics_factor <- data.table::copy(dt_metrics)
    dt_metrics_factor[[cellline_name]] <- factor(dt_metrics_factor[[cellline_name]])
    dt_average_factor <- data.table::copy(dt_average)
    dt_average_factor[[cellline_name]] <- factor(dt_average_factor[[cellline_name]])
    plt_7 <- plot_dose_response_sa_qc_panel(dt_metrics = dt_metrics_factor,
                                            dt_average = dt_average_factor,
                                            cl_name = cl_name)
    expect_is(plt_7, "gg")
    expect_true(grepl(cl_name, plt_7[["labels"]][["title"]]))
  })

test_that("plot_dose_response_sa keeps every requested group with keep_all_groups", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
  cl <- unique(dt_metrics[["CellLineName"]])[1]
  drug <- unique(dt_metrics[["DrugName"]])[1]
  groups <- c("no_such_drug", drug)

  plt <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = cl, group_var = "DrugName",
                               group_names = groups, normalization_type = "RV", keep_all_groups = TRUE)
  sc <- ggplot2::ggplot_build(plt)$plot$scales$get_scales("colour")
  expect_identical(sc$get_limits(), groups)

  # by default the legend has only the groups with data
  plt <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = cl, group_var = "DrugName",
                               group_names = groups, normalization_type = "RV")
  sc <- ggplot2::ggplot_build(plt)$plot$scales$get_scales("colour")
  expect_identical(as.character(sc$get_limits()), drug)
})

# the labels of the concentration axis and of the response axis
sa_unit_tables <- function(unit = "uM", by_drug = NULL) {
  se <- gDRutils::get_synthetic_data("small")[[sa_name]]
  get_unit_tables(se, c("Metrics", "Averaged"), unit = unit, by_drug = by_drug)
}
# the same tables with the data of one drug and one cell line without a value to draw
without_values <- function(dt, drug, cl, columns) {
  out <- data.table::copy(dt)
  out[DrugName == drug & CellLineName == cl, (columns) := NA_real_]
  out
}

test_that("plot_dose_response_sa labels the axis with the unit that is stored with the object", {
  # the path of a user: the unit is set on the object, the converted table carries it, the plot shows it
  se <- gDRutils::get_synthetic_data("small")[[sa_name]]
  ids <- get_drug_ids(se)
  units <- stats::setNames(rep("uM", length(ids)), ids)
  units[["G00002"]] <- "nM"
  se <- gDRutils::set_drug_units(se, units)
  stored <- gDRutils::get_drug_units(se)
  expect_identical(stored[drug == "G00002"][["unit"]], "nM")
  expect_identical(stored[drug == "G00003"][["unit"]], "uM")

  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)
  expect_true(all(c("Concentration_unit", "Concentration_unit_source") %in% names(dt_metrics)))
  call_plot <- function(drug, ...) {
    plot_dose_response_sa(dt_metrics, dt_average, selection_name = drug, group_var = "CellLineName", ...)
  }
  expect_identical(call_plot("drug_002")[["labels"]][["x"]], unit_label("Concentration", "nM"))
  expect_identical(call_plot("drug_002")[["labels"]][["x"]], "Concentration [nM]")
  expect_identical(call_plot("drug_003")[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_identical(call_plot("drug_003")[["labels"]][["y"]], "GR")

  # the unit columns change the label only: the curves and the points are the same
  plain <- plot_dose_response_sa(drop_unit_columns(dt_metrics), drop_unit_columns(dt_average),
                                 selection_name = "drug_002", group_var = "CellLineName")
  expect_identical(ggplot2::ggplot_build(call_plot("drug_002"))$data, ggplot2::ggplot_build(plain)$data)
})

test_that("plot_dose_response_sa reads the unit columns that are named after the active concentration identifier", {
  # the unit columns of a table are named after the concentration identifier of the object that the table comes
  # from, and the plot finds them under the same identifiers as the concentrations: here "Dose"
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM"))
  to_dose <- function(dt_units) {
    out <- data.table::copy(dt_units)
    data.table::setnames(out,
                         c("Concentration", "Concentration_unit", "Concentration_unit_source"),
                         c("Dose", "Dose_unit", "Dose_unit_source"),
                         skip_absent = TRUE)
    out
  }
  dt_metrics <- to_dose(dt$Metrics)
  dt_average <- to_dose(dt$Averaged)
  expect_true(all(c("Dose", "Dose_unit", "Dose_unit_source") %in% names(dt_average)))
  gDRutils::with_identifiers(list(concentration = "Dose"), {
    expect_identical(gDRutils::get_unit_columns("concentration")$unit[["concentration"]], "Dose_unit")
    expect_warning(plt <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = "drug_002",
                                                group_var = "CellLineName"), NA)
    expect_identical(plt[["labels"]][["x"]], "Dose [nM]")
    expect_identical(plot_dose_response_sa(dt_metrics, dt_average, selection_name = "drug_003",
                                           group_var = "CellLineName")[["labels"]][["x"]],
                     "Dose [\U00B5M]")
  })

  # under identifiers that are not those of the table the unit is not found, and the warning names the
  # column that is looked for
  local_units_warning_reset()
  cnd <- get_first_warning(plot_dose_response_sa(dt_metrics, dt_average, selection_name = "drug_002",
                                                 group_var = "CellLineName"))
  expect_true(inherits(cnd, "gDRplots_units_assumed"))
  expect_match(conditionMessage(cnd), "Concentration_unit", fixed = TRUE)
})

test_that("plot_dose_response_sa draws an assumed unit as it is, with no warning of its own", {
  # an object without a unit record: its table has the default unit with the source assumed; gDRutils warns
  # about it when the table is made
  se <- gDRutils::get_synthetic_data("small")[[sa_name]]
  dt_metrics <- suppressWarnings(gDRutils::convert_se_assay_to_dt(se, "Metrics", include_units = TRUE))
  dt_average <- suppressWarnings(gDRutils::convert_se_assay_to_dt(se, "Averaged", include_units = TRUE))
  expect_setequal(dt_metrics[["Concentration_unit_source"]], "assumed")
  expect_setequal(dt_metrics[["Concentration_unit"]], gDRutils::get_default_concentration_unit())

  local_units_warning_reset()
  expect_warning(plt <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = "drug_002",
                                              group_var = "CellLineName"), NA)
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_false(.units_state$assumed_warned)
})

test_that("plot_dose_response_sa warns once about a table without unit columns and plots micromolar", {
  local_units_warning_reset()
  dt <- sa_unit_tables(by_drug = c(G00003 = "nM"))
  metrics <- drop_unit_columns(dt$Metrics)
  average <- drop_unit_columns(dt$Averaged)
  call_plot <- function() {
    plot_dose_response_sa(metrics, average, selection_name = "drug_003", group_var = "CellLineName")
  }
  cnd <- get_first_warning(call_plot())
  expect_true(inherits(cnd, "gDRplots_units_assumed"))
  expect_match(conditionMessage(cnd), "include_units = TRUE", fixed = TRUE)
  # the label is the default unit, whatever the object stores
  plt <- suppressWarnings(call_plot())
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_identical(plt[["labels"]][["x"]],
                   unit_label("Concentration", gDRutils::get_default_concentration_unit()))
  # one warning per session
  expect_warning(call_plot(), NA)
})

test_that("plot_dose_response_sa lists the units of the drugs that are drawn on the axis", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM", G00003 = "nM", G00004 = "uM"))
  drugs <- c("drug_002", "drug_003", "drug_004")
  cl <- "cellline_BA"
  call_plot <- function(dt_metrics, dt_average, group_names = drugs, ...) {
    plot_dose_response_sa(dt_metrics, dt_average, selection_name = cl, group_var = "DrugName",
                          group_names = group_names, ...)
  }
  expect_identical(call_plot(dt$Metrics, dt$Averaged)[["labels"]][["x"]], "Concentration [nM, \U00B5M]")
  expect_identical(call_plot(dt$Metrics, dt$Averaged, group_names = drugs[1:2])[["labels"]][["x"]],
                   "Concentration [nM]")

  # drug_004 has no value to draw in the cell line: its unit is not on the axis, and the legend can keep it
  metrics_na <- without_values(dt$Metrics, "drug_004", cl, c("x_inf", "x_0", "ec50", "h"))
  average_na <- without_values(dt$Averaged, "drug_004", cl, "x")
  plt <- call_plot(metrics_na, average_na)
  expect_identical(plt[["labels"]][["x"]], "Concentration [nM]")
  expect_identical(ggplot2::get_guide_data(plt, "colour")[[".label"]], drugs[1:2])
  plt <- call_plot(metrics_na, average_na, keep_all_groups = TRUE)
  expect_identical(plt[["labels"]][["x"]], "Concentration [nM]")
  expect_identical(ggplot2::get_guide_data(plt, "colour")[[".label"]], drugs)

  # no row at all for the drug in the cell line
  rows_out <- function(dt_any) dt_any[!(DrugName == "drug_004" & CellLineName == cl)]
  expect_identical(call_plot(rows_out(dt$Metrics), rows_out(dt$Averaged))[["labels"]][["x"]], "Concentration [nM]")

  # only the layers that are drawn give their units
  expect_identical(call_plot(metrics_na, dt$Averaged, plot_averaged_flag = FALSE)[["labels"]][["x"]],
                   "Concentration [nM]")
  expect_identical(call_plot(metrics_na, dt$Averaged, plot_averaged_flag = TRUE)[["labels"]][["x"]],
                   "Concentration [nM, \U00B5M]")
  expect_identical(call_plot(dt$Metrics, average_na, plot_fit_flag = FALSE)[["labels"]][["x"]],
                   "Concentration [nM]")
  expect_identical(call_plot(dt$Metrics, NULL)[["labels"]][["x"]], "Concentration [nM, \U00B5M]")
})

test_that("a curve with two units is an error of class gDRplots_mixed_units in the single-agent plots", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM", G00003 = "nM"))
  cl <- "cellline_BA"
  drugs <- c("drug_002", "drug_003")
  # the curve of drug_002 in the cell line has two units, in both tables
  mix_units <- function(dt_any) {
    out <- data.table::copy(dt_any)
    rows <- which(out[["DrugName"]] == drugs[1] & out[["CellLineName"]] == cl)
    out[rows[1], Concentration_unit := "uM"]
    out
  }
  metrics <- mix_units(dt$Metrics)
  averaged <- mix_units(dt$Averaged)

  expect_error(plot_dose_response_sa(metrics, averaged, selection_name = cl, group_var = "DrugName",
                                     group_names = drugs),
               class = "gDRplots_mixed_units")
  expect_error(plot_dose_response_sa(metrics, averaged, selection_name = cl, group_var = "DrugName",
                                     group_names = drugs),
               "'drug_002' \\((nM, uM|uM, nM)\\)")
  expect_error(plot_dose_response_sa_by_CLs(metrics, averaged, cellline_name_vec = cl, drug_name_vec = drugs[1]),
               class = "gDRplots_mixed_units")
  expect_error(plot_dose_response_sa_by_drugs(metrics, averaged, cellline_name_vec = cl, drug_name_vec = drugs[1]),
               class = "gDRplots_mixed_units")
  expect_error(plot_dose_response_sa_qc(metrics, averaged, cl_name = cl, d_name = drugs[1]),
               class = "gDRplots_mixed_units")
  expect_error(plot_dose_response_sa_qc_panel(metrics, averaged, cl_name = cl, d_names = drugs),
               class = "gDRplots_mixed_units")

  # the other drug has one unit, and so has the curve of the first drug in the other table
  expect_s3_class(plot_dose_response_sa(metrics, averaged, selection_name = cl, group_var = "DrugName",
                                        group_names = drugs[2]), "ggplot")
})

test_that("plot_dose_response_sa takes the unit of each curve from its rows when a name has two identifiers", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "uM"))
  # in half of the cell lines the drug name drug_002 is on another identifier, stored in nM
  cls <- unique(dt$Metrics[["CellLineName"]])
  other <- cls[1:5]
  recode <- function(dt_any) {
    out <- data.table::copy(dt_any)
    out[DrugName == "drug_002" & CellLineName %in% other, c("Gnumber", "Concentration_unit") := list("G99999", "nM")]
    out
  }
  metrics <- recode(dt$Metrics)
  average <- recode(dt$Averaged)
  call_plot <- function(dt_metrics, dt_average, ...) {
    plot_dose_response_sa(dt_metrics, dt_average, selection_name = "drug_002", group_var = "CellLineName", ...)
  }
  # every curve is a cell line with one unit: both units are listed, in the same order for any order of the rows
  expect_identical(call_plot(metrics, average)[["labels"]][["x"]], "Concentration [nM, \U00B5M]")
  reversed <- call_plot(metrics[rev(seq_len(NROW(metrics)))], average[rev(seq_len(NROW(average)))])
  expect_identical(reversed[["labels"]][["x"]], "Concentration [nM, \U00B5M]")
  # only the cell lines with the other identifier
  expect_identical(call_plot(metrics, average, group_names = other)[["labels"]][["x"]], "Concentration [nM]")
  expect_identical(call_plot(metrics, average, group_names = setdiff(cls, other))[["labels"]][["x"]],
                   "Concentration [\U00B5M]")

  # one curve that mixes the two identifiers is an error: its concentrations are not of one unit
  cl <- cls[1]
  extra <- data.table::copy(dt$Metrics[DrugName == "drug_002" & CellLineName == cl])
  extra[, c("Gnumber", "Concentration_unit") := list("G99999", "nM")]
  extra_avg <- data.table::copy(dt$Averaged[DrugName == "drug_002" & CellLineName == cl])
  extra_avg[, c("Gnumber", "Concentration_unit") := list("G99999", "nM")]
  expect_error(plot_dose_response_sa(rbind(dt$Metrics, extra), rbind(dt$Averaged, extra_avg),
                                     selection_name = cl, group_var = "DrugName", group_names = "drug_002"),
               "'drug_002' \\(nM, uM\\)|'drug_002' \\(uM, nM\\)")
})

test_that("plot_dose_response_sa ignores the rows without a drug when it reads the units", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM"))
  metrics <- data.table::copy(dt$Metrics)
  average <- data.table::copy(dt$Averaged)
  # a row of another drug with a missing unit and a missing identifier is not drawn here
  metrics[DrugName == "drug_003", c("Gnumber", "Concentration_unit") := list(NA_character_, NA_character_)]
  average[DrugName == "drug_003", c("Gnumber", "Concentration_unit") := list(NA_character_, NA_character_)]
  plt <- plot_dose_response_sa(metrics, average, selection_name = "cellline_BA", group_var = "DrugName",
                               group_names = c("drug_002", "drug_003"))
  expect_identical(plt[["labels"]][["x"]], "Concentration [nM]")
  # the drug alone has no unit to give: the default
  plt <- plot_dose_response_sa(metrics, average, selection_name = "cellline_BA", group_var = "DrugName",
                               group_names = "drug_003")
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")
})

test_that("plot_dose_response_sa has ticks for all the concentrations, in any unit", {
  dt <- sa_unit_tables()
  x_scale <- function(plt) plt$scales$get_scales("x")
  call_plot <- function(dt_metrics, dt_average) {
    plot_dose_response_sa(dt_metrics, dt_average, selection_name = "drug_002", group_var = "CellLineName")
  }

  # the concentrations of the synthetic data are in the usual window: the ticks are the ones of the axis
  plt <- call_plot(dt$Metrics, dt$Averaged)
  expect_equal(x_scale(plt)$breaks, -5:2)
  expect_identical(x_scale(plt)$labels, c("1e-5", "1e-4", "0.001", "0.01", "0.1", "1", "10", "100"))

  # the same screen in nanomolar: the numbers are 1000 times larger and reach 10000
  to_nano <- get_unit_tables(gDRutils::get_synthetic_data("small")[[sa_name]], c("Metrics", "Averaged"), unit = "nM")
  nano_metrics <- data.table::copy(to_nano$Metrics)
  nano_metrics[, c("ec50", "xc50", "maxlog10Concentration") := list(ec50 * 1000, xc50 * 1000,
                                                                  maxlog10Concentration + 3)]
  nano_average <- data.table::copy(to_nano$Averaged)
  nano_average[, Concentration := Concentration * 1000]
  plt <- call_plot(nano_metrics, nano_average)
  expect_equal(max(nano_average$Concentration), 10000)
  expect_equal(x_scale(plt)$breaks, -5:4)
  expect_identical(utils::tail(x_scale(plt)$labels, 2), c("1e3", "1e4"))
  expect_identical(plt[["labels"]][["x"]], "Concentration [nM]")
})

test_that("plot_dose_response_sa labels the response axis with the label of the experiment type", {
  dt <- sa_unit_tables()
  call_plot <- function(...) {
    plot_dose_response_sa(dt$Metrics, dt$Averaged, selection_name = "drug_002", group_var = "CellLineName", ...)
  }

  expect_identical(call_plot()[["labels"]][["y"]], "GR")
  expect_identical(call_plot(normalization_type = "RV")[["labels"]][["y"]], "RV")
  expect_identical(call_plot(experiment_type = sa_name)[["labels"]][["y"]], registry_label(sa_name, "GR"))
  expect_identical(call_plot(experiment_type = sa_key, normalization_type = "RV")[["labels"]][["y"]],
                   registry_label(sa_name, "RV"))
  # a type that is not registered has no label to give
  expect_warning(plt <- call_plot(experiment_type = "no-such-type"), "not registered")
  expect_identical(plt[["labels"]][["y"]], "GR")
  # the labels of the axes are independent
  expect_identical(call_plot(experiment_type = sa_key)[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_error(call_plot(experiment_type = 1), "experiment_type")
  expect_error(call_plot(experiment_type = c(sa_key, combo_key)), "experiment_type")
})

test_that("plot_dose_response_sa labels a plot without data with the default unit", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM"))
  plt <- plot_dose_response_sa(dt$Metrics, dt$Averaged, selection_name = "no_such_drug",
                               group_var = "CellLineName", experiment_type = sa_name)
  expect_length(plt[["layers"]], 0)
  expect_identical(plt[["labels"]][["y"]], registry_label(sa_name, "GR"))
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_warning(plt <- plot_dose_response_sa(dt$Metrics, dt$Averaged, selection_name = "no_such_drug",
                                              group_var = "CellLineName"), NA)
})

test_that("the by-drug and by-cell-line wrappers pass the label of the experiment type to every plot", {
  dt <- sa_unit_tables(by_drug = c(G00003 = "nM", G00004 = "uM", G00005 = "pM"))
  drugs <- c("drug_003", "drug_004", "drug_005")
  cls <- unique(dt$Metrics[["CellLineName"]])[1:3]
  gr_label <- registry_label(sa_name, "GR")
  rv_label <- registry_label(sa_name, "RV")

  by_cls <- plot_dose_response_sa_by_CLs(dt$Metrics, dt$Averaged, cellline_name_vec = cls, drug_name_vec = drugs,
                                         normalization_type = "RV", experiment_type = sa_name)
  by_drugs <- plot_dose_response_sa_by_drugs(dt$Metrics, dt$Averaged, cellline_name_vec = cls,
                                             drug_name_vec = drugs, experiment_type = sa_key)
  expect_true(all(vapply(by_cls, function(plt) identical(plt[["labels"]][["y"]], rv_label), logical(1))))
  expect_true(all(vapply(by_drugs, function(plt) identical(plt[["labels"]][["y"]], gr_label), logical(1))))
  expect_warning(plot_dose_response_sa_by_CLs(dt$Metrics, dt$Averaged, cellline_name_vec = cls[1],
                                              drug_name_vec = drugs[1], experiment_type = "no-such-type"),
                 "not registered")
  expect_error(plot_dose_response_sa_by_drugs(dt$Metrics, dt$Averaged, experiment_type = 1), "experiment_type")

  # a plot of the list is the plot of the function that draws it: the same labels, the same layers
  direct <- plot_dose_response_sa(dt$Metrics, dt$Averaged, selection_name = drugs[2], group_var = "CellLineName",
                                  group_names = cls, normalization_type = "RV", experiment_type = sa_name)
  expect_identical(by_cls[[drugs[2]]][["labels"]], direct[["labels"]])
  expect_identical(ggplot2::ggplot_build(by_cls[[drugs[2]]])$data, ggplot2::ggplot_build(direct)$data)
  direct <- plot_dose_response_sa(dt$Metrics, dt$Averaged, selection_name = cls[2], group_var = "DrugName",
                                  group_names = drugs, experiment_type = sa_key)
  expect_identical(by_drugs[[cls[2]]][["labels"]], direct[["labels"]])
})

test_that("the by-cell-line wrapper labels each plot with the unit of its drug, whatever the order", {
  dt <- sa_unit_tables(by_drug = c(G00003 = "nM", G00004 = "uM", G00005 = "pM"))
  drugs <- c("drug_003", "drug_004", "drug_005")
  cls <- unique(dt$Metrics[["CellLineName"]])[1:3]
  expected <- c(drug_003 = "Concentration [nM]", drug_004 = "Concentration [\U00B5M]",
                drug_005 = "Concentration [pM]")
  for (drug_order in list(drugs, rev(drugs), drugs[c(2, 3, 1)])) {
    by_cls <- plot_dose_response_sa_by_CLs(dt$Metrics, dt$Averaged, cellline_name_vec = cls,
                                           drug_name_vec = drug_order)
    expect_identical(names(by_cls), drug_order)
    expect_identical(vapply(by_cls, function(plt) plt[["labels"]][["x"]], character(1)), expected[drug_order])
  }
  # a drug that is not in the data has no plot, and the others keep their labels
  by_cls <- plot_dose_response_sa_by_CLs(dt$Metrics, dt$Averaged, cellline_name_vec = cls,
                                         drug_name_vec = c("no_such_drug", drugs[3], drugs[1]))
  expect_identical(vapply(by_cls, function(plt) plt[["labels"]][["x"]], character(1)),
                   expected[c(drugs[3], drugs[1])])
})

test_that("the by-drug wrapper labels each plot with the units of the drugs that it draws", {
  dt <- sa_unit_tables(by_drug = c(G00003 = "nM", G00004 = "uM", G00005 = "pM"))
  drugs <- c("drug_003", "drug_004", "drug_005")
  cls <- unique(dt$Metrics[["CellLineName"]])[1:3]
  by_drugs <- plot_dose_response_sa_by_drugs(dt$Metrics, dt$Averaged, cellline_name_vec = cls, drug_name_vec = drugs)
  expect_identical(names(by_drugs), cls)
  expect_true(all(vapply(by_drugs, function(plt) identical(plt[["labels"]][["x"]], "Concentration [nM, pM, \U00B5M]"),
                         logical(1))))

  # the cell line without data for drug_005 does not show its unit
  rows_out <- function(dt_any) dt_any[!(DrugName == "drug_005" & CellLineName == cls[2])]
  by_drugs <- plot_dose_response_sa_by_drugs(rows_out(dt$Metrics), rows_out(dt$Averaged), cellline_name_vec = cls,
                                             drug_name_vec = drugs)
  expect_identical(by_drugs[[cls[1]]][["labels"]][["x"]], "Concentration [nM, pM, \U00B5M]")
  expect_identical(by_drugs[[cls[2]]][["labels"]][["x"]], "Concentration [nM, \U00B5M]")
  expect_identical(by_drugs[[cls[3]]][["labels"]][["x"]], "Concentration [nM, pM, \U00B5M]")
})

test_that("the quality control curves are labelled with the unit of the drug and the experiment type", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM", G00003 = "pM"))
  cl <- unique(dt$Metrics[["CellLineName"]])[1]
  drugs <- c("drug_002", "drug_003")

  plt <- plot_dose_response_sa_qc(dt$Metrics, dt$Averaged, cl_name = cl, d_name = drugs[1])
  expect_identical(plt[["labels"]][["x"]], "Concentration [nM]")
  expect_identical(plt[["labels"]][["y"]], "GR")
  plt <- plot_dose_response_sa_qc(dt$Metrics, dt$Averaged, cl_name = cl, d_name = drugs[2],
                                  normalization_type = "RV", experiment_type = sa_name)
  expect_identical(plt[["labels"]][["x"]], "Concentration [pM]")
  expect_identical(plt[["labels"]][["y"]], registry_label(sa_name, "RV"))
  plt <- plot_dose_response_sa_qc(dt$Metrics, dt$Averaged, cl_name = cl, d_name = "drug_004")
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")

  # the plot without data for the pair has the default unit and the label of the experiment type
  dt_met_lack <- dt$Metrics[!(CellLineName == cl & DrugName == drugs[1])]
  dt_avg_lack <- dt$Averaged[!(CellLineName == cl & DrugName == drugs[1])]
  plt <- plot_dose_response_sa_qc(dt_met_lack, dt_avg_lack, cl_name = cl, d_name = drugs[1],
                                  experiment_type = sa_key)
  expect_length(plt[["layers"]], 0)
  expect_identical(plt[["labels"]][["x"]], "Concentration [\U00B5M]")
  expect_identical(plt[["labels"]][["y"]], registry_label(sa_name, "GR"))

  expect_error(plot_dose_response_sa_qc(dt$Metrics, dt$Averaged, cl_name = cl, d_name = drugs[1],
                                        experiment_type = 1), "experiment_type")
  # no unit columns: micromolar, with the warning of the session given already
  expect_identical(plot_dose_response_sa_qc(drop_unit_columns(dt$Metrics), drop_unit_columns(dt$Averaged),
                                            cl_name = cl, d_name = drugs[1])[["labels"]][["x"]],
                   "Concentration [\U00B5M]")
})

test_that("the facets of the quality control panel share an axis that lists the units of the drugs with data", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM", G00003 = "pM", G00004 = "uM"))
  cl <- unique(dt$Metrics[["CellLineName"]])[1]
  drugs <- c("drug_002", "drug_003", "drug_004")

  panel <- plot_dose_response_sa_qc_panel(dt$Metrics, dt$Averaged, cl_name = cl, d_names = drugs)
  expect_identical(panel[["labels"]][["x"]], "Concentration [nM, pM, \U00B5M]")
  expect_identical(panel[["labels"]][["y"]], "GR")
  panel <- plot_dose_response_sa_qc_panel(dt$Metrics, dt$Averaged, cl_name = cl, d_names = drugs[1:2],
                                          experiment_type = sa_name)
  expect_identical(panel[["labels"]][["x"]], "Concentration [nM, pM]")
  expect_identical(panel[["labels"]][["y"]], registry_label(sa_name, "GR"))
  panel <- plot_dose_response_sa_qc_panel(dt$Metrics, dt$Averaged, cl_name = cl, d_names = drugs[2])
  expect_identical(panel[["labels"]][["x"]], "Concentration [pM]")

  # a drug with no value to draw is a facet without its unit on the axis
  metrics_na <- without_values(dt$Metrics, "drug_004", cl, c("x_inf", "x_0", "ec50", "h"))
  average_na <- without_values(dt$Averaged, "drug_004", cl, "x")
  panel <- plot_dose_response_sa_qc_panel(metrics_na, average_na, cl_name = cl, d_names = drugs)
  expect_identical(panel[["labels"]][["x"]], "Concentration [nM, pM]")
  rows_out <- function(dt_any) dt_any[!(DrugName == "drug_004" & CellLineName == cl)]
  panel <- plot_dose_response_sa_qc_panel(rows_out(dt$Metrics), rows_out(dt$Averaged), cl_name = cl, d_names = drugs)
  expect_identical(panel[["labels"]][["x"]], "Concentration [nM, pM]")

  expect_error(plot_dose_response_sa_qc_panel(dt$Metrics, dt$Averaged, cl_name = cl, experiment_type = 1),
               "experiment_type")
})

test_that("a plot of a drug without values in the cell line has the default unit and the other drugs keep theirs", {
  dt <- sa_unit_tables(by_drug = c(G00002 = "nM", G00003 = "pM"))
  cl <- unique(dt$Metrics[["CellLineName"]])[1]
  metrics_na <- without_values(dt$Metrics, "drug_002", cl, c("x_inf", "x_0", "ec50", "h"))
  average_na <- without_values(dt$Averaged, "drug_002", cl, "x")
  x_label <- function(plt) plt[["labels"]][["x"]]
  default_label <- "Concentration [\U00B5M]"

  # a drug with values has the unit that is stored for it
  expect_identical(x_label(plot_dose_response_sa_qc(dt$Metrics, dt$Averaged, cl_name = cl, d_name = "drug_002")),
                   "Concentration [nM]")
  expect_identical(x_label(plot_dose_response_sa_qc(metrics_na, average_na, cl_name = cl, d_name = "drug_003")),
                   "Concentration [pM]")

  # the single quality control plot, the panel and the curves of the drug draw nothing: the default unit
  expect_identical(x_label(plot_dose_response_sa_qc(metrics_na, average_na, cl_name = cl, d_name = "drug_002")),
                   default_label)
  expect_identical(x_label(plot_dose_response_sa_qc_panel(metrics_na, average_na, cl_name = cl,
                                                          d_names = "drug_002")),
                   default_label)
  expect_identical(x_label(plot_dose_response_sa(metrics_na, average_na, selection_name = "drug_002",
                                                 group_var = "CellLineName", group_names = cl)),
                   default_label)

  # the panel and the curves of both drugs have the unit of the drug with values only
  expect_identical(x_label(plot_dose_response_sa_qc_panel(metrics_na, average_na, cl_name = cl,
                                                          d_names = c("drug_002", "drug_003"))),
                   "Concentration [pM]")
  expect_identical(x_label(plot_dose_response_sa(metrics_na, average_na, selection_name = cl,
                                                 group_var = "DrugName", group_names = c("drug_002", "drug_003"))),
                   "Concentration [pM]")
})

test_that("the by_CLs and by_drugs wrappers draw the fit source they are given", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- add_second_fit_source(gDRutils::convert_se_assay_to_dt(se, "Metrics"))
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
  cell_lines <- unique(dt_metrics[["CellLineName"]])[2:4]
  drugs <- unique(dt_metrics[["DrugName"]])[5:6]

  for (src in c("gDR", "alt")) {
    by_cls <- plot_dose_response_sa_by_CLs(dt_metrics, dt_average,
                                           cellline_name_vec = cell_lines, drug_name_vec = drugs,
                                           normalization_type = "RV", fit_source = src)
    by_drugs <- plot_dose_response_sa_by_drugs(dt_metrics, dt_average,
                                               cellline_name_vec = cell_lines[1], drug_name_vec = drugs,
                                               normalization_type = "RV", fit_source = src)
    expect_named(by_cls, drugs)
    expect_named(by_drugs, cell_lines[1])

    # the plots of the wrappers are the ones of a direct call for the same source
    for (drug in drugs) {
      single <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = drug,
                                      group_var = "CellLineName", group_names = cell_lines,
                                      normalization_type = "RV", fit_source = src)
      expect_equal(get_layer_data(by_cls[[drug]]), get_layer_data(single))
    }
    single <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = cell_lines[1],
                                    group_var = "DrugName", group_names = drugs,
                                    normalization_type = "RV", fit_source = src)
    expect_equal(get_layer_data(by_drugs[[1]]), get_layer_data(single))
    # both the observed points and the fitted curves are there
    layers <- get_layer_data(single, geom = c("GeomPoint", "GeomLine"))
    expect_length(layers, 2L)
    expect_true(all(vapply(layers, NROW, integer(1)) > 0))
  }

  # the two sources have different curves
  curves <- function(src) {
    plt <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = drugs[1],
                                 group_var = "CellLineName", group_names = cell_lines,
                                 normalization_type = "RV", fit_source = src)
    get_layer_data(plt, geom = "GeomLine")[[1]]
  }
  expect_false(isTRUE(all.equal(curves("gDR")[["y"]], curves("alt")[["y"]])))
  # default fit_source
  by_cls_default <- plot_dose_response_sa_by_CLs(dt_metrics, dt_average,
                                                 cellline_name_vec = cell_lines, drug_name_vec = drugs,
                                                 normalization_type = "RV")
  expect_equal(get_layer_data(by_cls_default[[drugs[1]]], geom = "GeomLine")[[1]], curves("gDR"))
})

test_that("the single-agent curve plots warn about a fit source without rows", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- add_second_fit_source(gDRutils::convert_se_assay_to_dt(se, "Metrics"))
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")
  cell_lines <- unique(dt_metrics[["CellLineName"]])[2:4]
  drugs <- unique(dt_metrics[["DrugName"]])[5:6]
  msg <- "fit_source 'no_such_source' for normalization type 'RV'; the fit sources of the data are: 'gDR', 'alt'"

  # a fit source without rows: the warning names the cause, and the plots have no curves
  # (the Averaged assay has no fit source column, so its points are drawn)
  expect_warning(
    plt <- plot_dose_response_sa(dt_metrics, dt_average, drugs[1], "CellLineName", cell_lines, "RV",
                                 fit_source = "no_such_source"),
    msg, fixed = TRUE)
  expect_s3_class(plt, "ggplot")
  expect_length(get_layer_data(plt, geom = "GeomLine"), 0L)
  expect_length(get_layer_data(plt, geom = "GeomPoint"), 1L)
  expect_warning(
    plts <- plot_dose_response_sa_by_CLs(dt_metrics, dt_average, cell_lines, drugs, "RV",
                                         fit_source = "no_such_source"),
    msg, fixed = TRUE)
  expect_named(plts, drugs)
  expect_length(get_layer_data(plts[[1]], geom = "GeomLine"), 0L)
  # without fits there are no cell lines to draw
  expect_warning(
    plts <- plot_dose_response_sa_by_drugs(dt_metrics, dt_average, cell_lines, drugs, "RV",
                                           fit_source = "no_such_source"),
    msg, fixed = TRUE)
  expect_length(plts, 0L)
  expect_warning(
    plt <- plot_dose_response_sa_qc(dt_metrics, dt_average, cell_lines[1], drugs[1], "RV",
                                    fit_source = "no_such_source"),
    msg, fixed = TRUE)
  expect_s3_class(plt, "ggplot")
  expect_warning(
    plt <- plot_dose_response_sa_qc_panel(dt_metrics, dt_average, cell_lines[1], drugs, "RV",
                                          fit_source = "no_such_source"),
    msg, fixed = TRUE)
  expect_s3_class(plt, "ggplot")

  # one warning per call: the inner calls of the wrappers get the rows of the source only
  warns <- testthat::capture_warnings(
    plot_dose_response_sa_by_CLs(dt_metrics, dt_average, cell_lines, drugs, "RV", fit_source = "no_such_source"))
  expect_length(warns, 1L)
  warns <- testthat::capture_warnings(
    plot_dose_response_sa_by_drugs(dt_metrics, dt_average, cell_lines, drugs, "RV", fit_source = "no_such_source"))
  expect_length(warns, 1L)

  # a fit source of the table gives no warning and plots with data
  for (src in c("gDR", "alt")) {
    expect_warning(
      plts <- plot_dose_response_sa_by_CLs(dt_metrics, dt_average, cell_lines, drugs, "RV", fit_source = src),
      NA)
    expect_gt(length(get_layer_data(plts[[1]], geom = c("GeomPoint", "GeomLine"))), 0L)
    expect_warning(
      plts <- plot_dose_response_sa_by_drugs(dt_metrics, dt_average, cell_lines, drugs, "RV", fit_source = src),
      NA)
    expect_gt(length(get_layer_data(plts[[1]], geom = c("GeomPoint", "GeomLine"))), 0L)
  }
})

test_that("the single-agent wrappers reject a NULL fit source", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  dt_average <- gDRutils::convert_se_assay_to_dt(se, "Averaged")

  expect_error(plot_dose_response_sa_by_CLs(dt_metrics, dt_average, normalization_type = "RV", fit_source = NULL),
               "Assertion on 'fit_source' failed: Must be of type 'string'")
  expect_error(plot_dose_response_sa_by_drugs(dt_metrics, dt_average, normalization_type = "RV", fit_source = NULL),
               "Assertion on 'fit_source' failed: Must be of type 'string'")
})
