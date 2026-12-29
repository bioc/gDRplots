context("Test combo_plots")

test_that("heatmap_combo_metrics works as expected", {
  cl_name <- "cellline_FD"
  drug1_name <- "drug_011"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_isobolograms <- gDRutils::convert_se_assay_to_dt(se, "isobolograms")

  dt_excess_sub <-
    dt_excess[DrugName == drug1_name & DrugName_2 == drug2_name & CellLineName == cl_name, ]

  plt_1 <- heatmap_combo_metrics(dt_excess,
                                 dt_isobolograms,
                                 drug1_name, drug2_name,
                                 cl_name) # default
  expect_is(plt_1, "gg")
  expect_true(grepl("GR", plt_1[["labels"]][["title"]]))
  expect_true(grepl("GR", plt_1[["labels"]][["fill"]]))
  expect_true(grepl("Smooth", plt_1[["labels"]][["title"]]))
  expect_true(grepl("Smooth", plt_1[["labels"]][["fill"]]))
  expect_true(any(grepl(drug1_name, plt_1[["labels"]][["y"]])))
  expect_true(any(grepl(drug2_name, plt_1[["labels"]][["x"]])))
  expect_length(plt_1[["layers"]], 2) # heatmap + isobolograms # nolint
  expect_length(unique(ggplot2::ggplot_build(plt_1)[["data"]][[2]][["colour"]]), 3) # iso_levels
  default_lim <- round(prep_hm_limits(dt_excess_sub[normalization_type == "GR", ][["smooth"]]), 0)
  expect_equal(range(as.numeric(ggplot2::get_guide_data(plt_1, "fill")[[".label"]])), default_lim)

  norm_type <- "RV"
  plt_2 <- heatmap_combo_metrics(dt_excess,
                                 dt_isobolograms = NULL,
                                 drug1_name, drug2_name,
                                 cl_name,
                                 metric = "bliss_excess",
                                 normalization_type = norm_type,
                                 show_values = TRUE)
  expect_is(plt_2, "gg")
  expect_true(grepl(norm_type, plt_2[["labels"]][["title"]]))
  expect_true(grepl(norm_type, plt_2[["labels"]][["fill"]]))
  expect_true(grepl("Bliss Excess", plt_2[["labels"]][["title"]]))
  expect_true(grepl("Bliss Excess", plt_2[["labels"]][["fill"]]))
  expect_length(plt_2[["layers"]], 2) # heatmap + numbers # nolint
  expect_length(ggplot2::ggplot_build(plt_2)[["data"]], 2)
  expect_equal(
    NROW(ggplot2::ggplot_build(plt_2)[["data"]][[2]][["label"]]),
    NROW(dt_excess[DrugName == drug1_name & DrugName_2 == drug2_name & CellLineName == cl_name &
                     normalization_type == norm_type]$bliss_excess))

  ls_col_1 <- c("#008B8B", "#FFA500", "#FFFFFF")
  plt_3 <- heatmap_combo_metrics(dt_excess,
                                 dt_isobolograms,
                                 drug1_name, drug2_name,
                                 cl_name,
                                 metric = "hsa_excess",
                                 colors_vec_excess = ls_col_1,
                                 limit = c(NA, NA),
                                 iso_levels = NULL)
  expect_is(plt_3, "gg")
  expect_true(grepl("HSA Excess", plt_3[["labels"]][["title"]]))
  expect_true(grepl("HSA Excess", plt_3[["labels"]][["fill"]]))
  expect_length(plt_3[["layers"]], 1) # heatmap # nolint
  expect_length(ggplot2::ggplot_build(plt_3)[["data"]], 1)
  expect_true(any(ls_col_1 %in% unique(ggplot2::ggplot_build(plt_3)[["data"]][[1]][["fill"]])))
  # without limits the fill scale spans the data
  lim_fill <- range(dt_excess_sub[normalization_type == "GR", ] [["hsa_excess"]], na.rm = TRUE)
  expect_equal(ggplot2::ggplot_build(plt_3)$plot$scales$get_scales("fill")$get_limits(), lim_fill)

  plt_4 <- heatmap_combo_metrics(dt_excess,
                                 dt_isobolograms,
                                 drug1_name, drug2_name,
                                 cl_name,
                                 iso_levels = c("0.2", "0.4"),
                                 colors_vec_excess = ls_col_1)
  expect_false(any(ls_col_1 %in% unique(ggplot2::ggplot_build(plt_4)[["data"]][[1]][["fill"]])))
  expect_true(any(.get_smooth_palette(50) %in% unique(ggplot2::ggplot_build(plt_4)[["data"]][[1]][["fill"]])))
  expect_equal(NROW(unique(ggplot2::ggplot_build(plt_4)[["data"]][[2]][["colour"]])),
               NROW(c("0.2", "0.4")))
  expect_equal(plt_4[["labels"]][["colour"]], "Iso Levels")

  plt_5 <- heatmap_combo_metrics(dt_excess,
                                 dt_isobolograms,
                                 drug1_name, drug2_name,
                                 cl_name,
                                 metric = "bliss_excess",
                                 colors_vec_smooth = ls_col_1,
                                 limit = c(-0.1, 0.1))
  expect_false(any(ls_col_1 %in% unique(ggplot2::ggplot_build(plt_5)[["data"]][[1]][["fill"]])))
  expect_true(any(.get_excess_palette(50) %in% unique(ggplot2::ggplot_build(plt_5)[["data"]][[1]][["fill"]])))
  expect_equal(range(as.numeric(ggplot2::get_guide_data(plt_5, "fill")[[".label"]])), c(-0.1, 0.1))

  plt_1_swap_axes <- heatmap_combo_metrics(dt_excess,
                                           dt_isobolograms,
                                           drug1_name, drug2_name,
                                           cl_name,
                                           swap_axes = TRUE)
  expect_true(any(grepl(drug1_name, plt_1_swap_axes[["labels"]][["x"]])))
  expect_true(any(grepl(drug2_name, plt_1_swap_axes[["labels"]][["y"]])))
  expect_equal(plt_1_swap_axes[["data"]][["pos_y"]], plt_1[["data"]][["pos_x"]])
  expect_equal(plt_1_swap_axes[["data"]][["pos_x"]], plt_1[["data"]][["pos_y"]])
  expect_equal(plt_1_swap_axes[["data"]][["smooth"]], plt_1[["data"]][["smooth"]])

  # lack of data
  expect_warning(
    plt_6 <- heatmap_combo_metrics(dt_excess[normalization_type == "RV"],
                                   dt_isobolograms,
                                   drug1_name, drug2_name,
                                   cl_name),
    class = "gDRplots_normalization_absent"
  )
  expect_is(plt_6, "gg")
  expect_true(any(grepl(drug1_name, plt_6[["labels"]][["y"]])))
  expect_true(any(grepl(drug2_name, plt_6[["labels"]][["x"]])))
  expect_length(ggplot2::ggplot_build(plt_6)[["data"]][[1]], 0)

  # scenario: iso_level column is a factor
  dt_isobolograms_factor <- data.table::copy(dt_isobolograms)
  dt_isobolograms_factor[["iso_level"]] <- factor(dt_isobolograms_factor[["iso_level"]])
  plt_7 <- heatmap_combo_metrics(dt_excess,
                                 dt_isobolograms_factor,
                                 drug1_name, drug2_name,
                                 cl_name)
  expect_equal(ggplot2::get_guide_data(plt_7, "colour")[[".label"]],
               ggplot2::get_guide_data(plt_1, "colour")[[".label"]])

  # scenario: DrugName/DrugName_2/CellLineName columns are factors
  dt_excess_factor <- data.table::copy(dt_excess)
  dt_excess_factor[["DrugName"]] <- factor(dt_excess_factor[["DrugName"]])
  dt_excess_factor[["DrugName_2"]] <- factor(dt_excess_factor[["DrugName_2"]])
  dt_excess_factor[["CellLineName"]] <- factor(dt_excess_factor[["CellLineName"]])
  plt_8 <- heatmap_combo_metrics(dt_excess_factor,
                                 dt_isobolograms,
                                 drug1_name, drug2_name,
                                 cl_name)
  expect_is(plt_8, "gg")
  expect_equal(plt_8[["data"]], plt_1[["data"]])
})

test_that("heatmap_combo_metrics accepts any numeric column as metric", {
  cl_name <- "cellline_FD"
  drug1_name <- "drug_011"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_excess[, `:=`(fitted_surface = smooth, fit_residual = hsa_excess)]
  fill_of <- function(plt) ggplot2::layer_data(plt, 1)[["fill"]]

  plt_smooth <- heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name)
  plt_surface <- heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name,
                                       metric = "fitted_surface", scale_type = "smooth")
  expect_identical(fill_of(plt_surface), fill_of(plt_smooth))

  plt_hsa <- heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name, metric = "hsa_excess")
  plt_residual <- heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name,
                                        metric = "fit_residual", scale_type = "excess")
  expect_identical(fill_of(plt_residual), fill_of(plt_hsa))

  # values outside the native range are capped only on the smooth scale
  dt_excess[, wide := NA_real_]
  dt_excess[CellLineName == cl_name & DrugName == drug1_name & DrugName_2 == drug2_name &
              normalization_type == "GR", wide := seq(-3, 6, length.out = .N)]
  plt_wide <- heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name,
                                    metric = "wide", scale_type = "excess")
  expect_equal(range(plt_wide$data$wide), c(-3, 6))
  expect_equal(plt_wide$scales$get_scales("fill")$get_limits(), c(-6, 6))
  plt_wide_smooth <- heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name,
                                           metric = "wide", scale_type = "smooth")
  expect_equal(range(plt_wide_smooth$data$wide), c(-3, 1.1))

  expect_error(heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name, metric = "fitted_surface"),
               "set `scale_type`")
  expect_error(heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name, metric = "CellLineName"),
               "Assertion on 'metric' failed")
  expect_error(heatmap_combo_metrics(dt_excess, NULL, drug1_name, drug2_name, cl_name, scale_type = "other"),
               "Assertion on 'scale_type' failed")
})

test_that("heatmap_combo_metrics_panel works as expected", {
  cl_name <- "cellline_FD"
  drug1_name <- "drug_011"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_isobolograms <- gDRutils::convert_se_assay_to_dt(se, "isobolograms")

  plts_1 <- heatmap_combo_metrics_panel(dt_excess,
                                       dt_isobolograms,
                                       drug1_name,
                                       drug2_name,
                                       cl_name)
  expect_is(plts_1, "gg")
  expect_true(length(ggplot2::ggplot_build(plts_1)$data) >= 1)

  # scenario: list with default isolines
  normalization_type <- "RV"
  plts_2 <- heatmap_combo_metrics_panel(dt_excess,
                                        dt_isobolograms,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        normalization_type,
                                        show_values = TRUE,
                                        as_list = TRUE)
  expect_is(plts_2, "list")
  expect_equal(names(plts_2), c(names(gDRutils::get_combo_excess_field_names()), "iso_compare"))
  expect_true(all(vapply(
    seq_along(plts_2),
    function(i) grepl(normalization_type, plts_2[[i]]$labels$title), logical(1))))
  expect_true(all(vapply(
    seq_along(plts_2),
    function(i) grepl("Iso Levels", plts_2[[i]]$labels$linetype), logical(1))))
  expect_true(all(vapply(
    names(gDRutils::get_combo_excess_field_names()),
    function(i) "label" %in% names(ggplot2::ggplot_build(plts_2[[i]])[["data"]][[2]]), logical(1))))

  # scenario: list with defined isolines
  iso_lvl <- c("0.2", "0.4")
  plts_3 <- heatmap_combo_metrics_panel(dt_excess,
                                        dt_isobolograms,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        iso_levels = iso_lvl,
                                        as_list = TRUE)
  expect_is(plts_3, "list")
  expect_equal(names(plts_3), c(names(gDRutils::get_combo_excess_field_names()), "iso_compare"))
  expect_equal(NROW(unique(ggplot2::ggplot_build(plts_3[["smooth"]])[["data"]][[2]][["colour"]])),
               NROW(iso_lvl))
  expect_equal(NROW(unique(ggplot2::ggplot_build(plts_3[["iso_compare"]])[["data"]][[3]][["colour"]])),
               NROW(iso_lvl))
  expect_equal(NROW(unique(ggplot2::ggplot_build(plts_3[["hsa_excess"]])[["data"]][[2]][["colour"]])),
               NROW(iso_lvl))
  expect_equal(NROW(unique(ggplot2::ggplot_build(plts_3[["bliss_excess"]])[["data"]][[2]][["colour"]])),
               NROW(iso_lvl))

  # scenario: list without isolines (iso_levels = NULL) and defined color palette for smooth heatmap
  ls_col_1 <- c("#008B8B", "#FFA500", "#FFFFFF")
  plts_4 <- heatmap_combo_metrics_panel(dt_excess,
                                        dt_isobolograms,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        iso_levels = NULL,
                                        colors_vec_smooth = ls_col_1,
                                        as_list = TRUE)
  expect_is(plts_4, "list")
  expect_true(all(vapply(seq_along(plts_4), function(x) is(plts_4[[x]], "gg"), logical(1))))
  expect_length(plts_4, 3) # smooth, hsa_excess, bliss_excess
  expect_equal(names(plts_4), c(names(gDRutils::get_combo_excess_field_names())))
  expect_true(all(ls_col_1 %in% plts_4[["smooth"]][["plot_env"]][["hm_color_palette"]]))

  # scenario: list without isolines (t_isobolograms = NULL) and defined color palette for excess heatmaps
  ls_col_2 <- c("#FF1493", "#350040")
  plts_5 <- heatmap_combo_metrics_panel(dt_excess,
                                        dt_isobolograms = NULL,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        colors_vec_excess = ls_col_2,
                                        as_list = TRUE)
  expect_is(plts_5, "list")
  expect_true(all(vapply(seq_along(plts_5), function(x) is(plts_5[[x]], "gg"), logical(1))))
  expect_length(plts_5, 3) # smooth, hsa_excess, bliss_excess
  expect_true(all(ls_col_2 %in% plts_5[["hsa_excess"]][["plot_env"]][["hm_color_palette"]]))

  # scenario: iso_level column is a factor
  dt_isobolograms_factor <- data.table::copy(dt_isobolograms)
  dt_isobolograms_factor[["iso_level"]] <- factor(dt_isobolograms_factor[["iso_level"]])
  plts_6_char <- heatmap_combo_metrics_panel(dt_excess,
                                             dt_isobolograms,
                                             drug1_name,
                                             drug2_name,
                                             cl_name,
                                             as_list = TRUE)
  plts_6_factor <- heatmap_combo_metrics_panel(dt_excess,
                                               dt_isobolograms_factor,
                                               drug1_name,
                                               drug2_name,
                                               cl_name,
                                               as_list = TRUE)
  expect_equal(ggplot2::get_guide_data(plts_6_factor[["smooth"]], "colour")[[".label"]],
               ggplot2::get_guide_data(plts_6_char[["smooth"]], "colour")[[".label"]])

  # scenario: lack data for selection
  dt_excess_ <-
    data.table::copy(dt_excess)[DrugName == drug1_name & DrugName_2 == drug2_name &
                                  CellLineName == cl_name][1:2, ]
  iso_cols <- gDRutils::get_header("iso_position")
  dt_isobolograms_ <-
    data.table::copy(dt_isobolograms)[DrugName == drug1_name & DrugName_2 == drug2_name &
                                        CellLineName == cl_name][, (iso_cols) := NA]
  plts_6 <- heatmap_combo_metrics_panel(dt_excess = dt_excess_,
                                        dt_isobolograms = dt_isobolograms_,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        as_list = TRUE)
  expect_is(plts_6, "list")
  expect_true(all(vapply(seq_along(plts_6), function(x) is(plts_6[[x]], "gg"), logical(1))))
  expect_length(plts_6, 3) # smooth, hsa_excess, bliss_excess
  expect_true(all(vapply(names(plts_6),
                         function(nm) NROW(ggplot2::ggplot_build(plts_6[[nm]])[["data"]][[1]]) == 0,
                         logical(1)))) # no excess data

  # scenario: unlikely excess data to be missing data, but isodata exists
  plts_7 <- heatmap_combo_metrics_panel(dt_excess = dt_excess_,
                                        dt_isobolograms,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        as_list = TRUE)
  expect_is(plts_7, "list")
  expect_true(all(vapply(seq_along(plts_7), function(x) is(plts_7[[x]], "gg"), logical(1))))
  expect_true(all(vapply(names(gDRutils::get_combo_excess_field_names()),
                         function(nm) NROW(ggplot2::ggplot_build(plts_7[[nm]])[["data"]][[1]]) == 0,
                         logical(1)))) # no excess data

  # scenario: as panel but 2x2
  plts_8 <- heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                        dt_isobolograms,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        one_row_panel = FALSE)
  expect_is(plts_8, "gg")
  expect_true(length(ggplot2::ggplot_build(plts_8)$data) >= 1)

  # scenario: as panel but 3x1
  plts_9 <- heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                        dt_isobolograms,
                                        drug1_name,
                                        drug2_name,
                                        cl_name,
                                        one_row_panel = TRUE)
  expect_is(plts_9, "gg")
  expect_true(length(ggplot2::ggplot_build(plts_9)$data) >= 2)

  # scenario: as list even if one_row_panel = TRUE
  plts_10 <- heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                         dt_isobolograms,
                                         drug1_name,
                                         drug2_name,
                                         cl_name,
                                         iso_levels = c("0.4", "0.6", "0.8"),
                                         as_list = TRUE,
                                         one_row_panel = TRUE)
  expect_is(plts_10, "list")
  expect_equal(names(plts_10), c(names(gDRutils::get_combo_excess_field_names()), "iso_compare"))

  # scenario: DrugName/DrugName_2/CellLineName columns are factors
  dt_excess_factor <- data.table::copy(dt_excess)
  dt_excess_factor[["DrugName"]] <- factor(dt_excess_factor[["DrugName"]])
  dt_excess_factor[["DrugName_2"]] <- factor(dt_excess_factor[["DrugName_2"]])
  dt_excess_factor[["CellLineName"]] <- factor(dt_excess_factor[["CellLineName"]])
  plts_11 <- heatmap_combo_metrics_panel(dt_excess_factor,
                                         dt_isobolograms,
                                         drug1_name,
                                         drug2_name,
                                         cl_name)
  expect_is(plts_11, "gg")
  expect_true(length(ggplot2::ggplot_build(plts_11)$data) >= 1)

  # checking assertions
  expect_error(heatmap_combo_metrics_panel(dt_excess = unlist(dt_excess),
                                           dt_isobolograms = dt_isobolograms,
                                           drug1_name = drug1_name,
                                           drug2_name = drug2_name,
                                           cl_name = cl_name),
               "Assertion on 'dt_excess' failed: Must be a data.table")
  expect_error(heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                           dt_isobolograms = dt_isobolograms,
                                           drug1_name = "unknown_drug",
                                           drug2_name = drug2_name,
                                           cl_name = cl_name),
               "Assertion on 'drug1_name' failed: Must be element of set")
  expect_error(heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                           dt_isobolograms = dt_isobolograms,
                                           drug1_name = drug1_name,
                                           drug2_name = drug2_name,
                                           cl_name = cl_name,
                                           normalization_type = "AB"),
               "is not declared by the experiment type")
  expect_error(heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                           dt_isobolograms = dt_isobolograms,
                                           drug1_name = drug1_name,
                                           drug2_name = drug2_name,
                                           cl_name = cl_name,
                                           as_list = "TRUE"),
               "Assertion on 'as_list' failed: Must be of type 'logical flag'")
  expect_error(heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                           dt_isobolograms = dt_isobolograms,
                                           drug1_name = drug1_name,
                                           drug2_name = drug2_name,
                                           cl_name = cl_name,
                                           one_row_panel = 0),
               "Assertion on 'one_row_panel' failed: Must be of type 'logical flag'")
  expect_error(heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                           dt_isobolograms = dt_isobolograms,
                                           drug1_name = drug1_name,
                                           drug2_name = drug2_name,
                                           cl_name = cl_name,
                                           swap_axes = "yes"),
               "Assertion on 'swap_axes' failed: Must be of type 'logical flag'")
  expect_error(heatmap_combo_metrics_panel(dt_excess = dt_excess,
                                           dt_isobolograms = dt_isobolograms,
                                           drug1_name = drug1_name,
                                           drug2_name = drug2_name,
                                           cl_name = cl_name,
                                           show_values = "yes"),
               "Assertion on 'show_values' failed: Must be of type 'logical flag'")

  # scenarios: heatmap_combo_metrics_panel works as expected when dt_isobolograms is NULL
  # test with dt_isobolograms as NULL
  plts_iso_1 <- heatmap_combo_metrics_panel(dt_excess,
                                            iso_levels = NULL,
                                            dt_isobolograms = NULL,
                                            drug1_name,
                                            drug2_name,
                                            cl_name)

  # check if the output is a ggplot object
  expect_is(plts_iso_1, "gg")

  normalization_type <- "RV"
  plts_iso_2 <- heatmap_combo_metrics_panel(dt_excess,
                                            iso_levels = NULL,
                                            dt_isobolograms = NULL,
                                            drug1_name,
                                            drug2_name,
                                            cl_name,
                                            as_list = TRUE)

  # check if the output is a list
  expect_is(plts_iso_2, "list")
  expect_length(plts_iso_2, 3)
  # check if names of the list are as expected
  expect_equal(names(plts_iso_2), names(gDRutils::get_combo_excess_field_names()))

  # check if switch_axes works as expected
  plts_iso_2_swap_axes <- heatmap_combo_metrics_panel(dt_excess,
                                                      iso_levels = NULL,
                                                      dt_isobolograms = NULL,
                                                      drug1_name,
                                                      drug2_name,
                                                      cl_name,
                                                      as_list = TRUE,
                                                      swap_axes = TRUE)
  expect_equal(plts_iso_2_swap_axes[["smooth"]][["labels"]][["x"]], plts_iso_2[["smooth"]][["labels"]][["y"]])
  expect_equal(plts_iso_2_swap_axes[["smooth"]][["labels"]][["y"]], plts_iso_2[["smooth"]][["labels"]][["x"]])
  expect_equal(plts_iso_2_swap_axes[["smooth"]][["data"]][["pos_y"]], plts_iso_2[["smooth"]][["data"]][["pos_x"]])
  expect_equal(plts_iso_2_swap_axes[["smooth"]][["data"]][["pos_x"]], plts_iso_2[["smooth"]][["data"]][["pos_y"]])
  expect_equal(plts_iso_2_swap_axes[["smooth"]][["data"]][["smooth"]], plts_iso_2[["smooth"]][["data"]][["smooth"]])
})

test_that("plot_combination_index works as expected", {
  cl_name <- "cellline_BC"
  drug1_name <- "drug_001"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_isobolograms <- gDRutils::convert_se_assay_to_dt(se, "isobolograms")

  plt_1 <- plot_combination_index(dt_excess,
                                  dt_isobolograms,
                                  drug1_name, drug2_name,
                                  cl_name) # default
  expect_is(plt_1, "gg")
  expect_length(plt_1[["layers"]], 3)
  expect_true(grepl(drug1_name, plt_1[["labels"]][["x"]]))
  expect_true(grepl(drug2_name, plt_1[["labels"]][["x"]]))
  expect_true(grepl("T=", plt_1[["labels"]][["title"]]))
  expect_true(grepl("GR", plt_1[["labels"]][["title"]]))

  plt_2 <- plot_combination_index(dt_excess = NULL,
                                  dt_isobolograms,
                                  drug1_name, drug2_name,
                                  cl_name,
                                  normalization_type = "RV",
                                  iso_levels = c("0.25", "0.75"),
                                  colors_vec_iso = c("#00008B", "#008B8B"))
  expect_is(plt_2, "gg")
  expect_length(plt_2[["layers"]], 3)
  expect_false(grepl("T=", plt_2[["labels"]][["title"]]))
  expect_true(grepl("RV", plt_2[["labels"]][["title"]]))
  expect_true(
    all(c("#00008B", "#008B8B") %in% unique(ggplot2::ggplot_build(plt_2)[["data"]][[3]][["colour"]])))

  plt_3 <- plot_combination_index(dt_excess,
                                  dt_isobolograms,
                                  drug1_name, drug2_name,
                                  cl_name,
                                  iso_levels = c("0.85", "0.9")) # not avialable
  expect_is(plt_3, "gg")
  expect_length(plt_3[["layers"]], 2)
  expect_true(grepl("T=", plt_3[["labels"]][["title"]]))
  expect_true(grepl("GR", plt_3[["labels"]][["title"]]))
  expect_false("colour" %in% names(plt_3[["labels"]])) # lack of `iso_levels`

  plt_4 <- plot_combination_index(dt_excess,
                                  dt_isobolograms,
                                  drug1_name, drug2_name,
                                  cl_name,
                                  normalization_type = "RV",
                                  iso_levels = c("0.2", "0.4"))
  expect_is(plt_4, "gg")
  expect_true(grepl("RV", plt_4[["labels"]][["title"]]))
  expect_equal(NROW(unique(ggplot2::ggplot_build(plt_4)[["data"]][[3]][["colour"]])),
               NROW(c("0.2", "0.4")))

  # scenario: iso_level column is a factor
  dt_isobolograms_factor <- data.table::copy(dt_isobolograms)
  dt_isobolograms_factor[["iso_level"]] <- factor(dt_isobolograms_factor[["iso_level"]])
  plt_5 <- plot_combination_index(dt_excess,
                                  dt_isobolograms_factor,
                                  drug1_name, drug2_name,
                                  cl_name)
  expect_equal(ggplot2::get_guide_data(plt_5, "colour")[[".label"]],
               ggplot2::get_guide_data(plt_1, "colour")[[".label"]])

  # scenario: DrugName/DrugName_2/CellLineName columns in dt_isobolograms are factors
  dt_isobolograms_factor_names <- data.table::copy(dt_isobolograms)
  dt_isobolograms_factor_names[["DrugName"]] <- factor(dt_isobolograms_factor_names[["DrugName"]])
  dt_isobolograms_factor_names[["DrugName_2"]] <- factor(dt_isobolograms_factor_names[["DrugName_2"]])
  dt_isobolograms_factor_names[["CellLineName"]] <- factor(dt_isobolograms_factor_names[["CellLineName"]])
  plt_6 <- plot_combination_index(dt_excess,
                                  dt_isobolograms_factor_names,
                                  drug1_name, drug2_name,
                                  cl_name)
  expect_is(plt_6, "gg")
  expect_true(grepl(drug1_name, plt_6[["labels"]][["x"]]))

  expect_error(plot_combination_index(dt_excess = unlist(dt_excess),
                                      dt_isobolograms = dt_isobolograms,
                                      drug1_name = drug1_name,
                                      drug2_name = drug2_name,
                                      cl_name = cl_name),
               "Assertion on 'dt_excess' failed: Must be a data.table")
  expect_error(plot_combination_index(dt_excess = dt_excess,
                                      dt_isobolograms = unlist(dt_isobolograms),
                                      drug1_name = drug1_name,
                                      drug2_name = drug2_name,
                                      cl_name = cl_name),
               "Assertion on 'dt_isobolograms' failed: Must be a data.table")
  expect_error(plot_combination_index(dt_excess = dt_excess,
                                      dt_isobolograms = dt_isobolograms,
                                      drug1_name = "unknown_drug",
                                      drug2_name = drug2_name,
                                      cl_name = cl_name),
               "Assertion on 'drug1_name' failed: Must be element of set")
  expect_error(plot_combination_index(dt_excess = dt_excess,
                                      dt_isobolograms = dt_isobolograms,
                                      drug1_name = drug1_name,
                                      drug2_name = drug2_name,
                                      cl_name = 1),
               "Assertion on 'cl_name' failed: Must be of type 'string'")
  expect_error(plot_combination_index(dt_excess = dt_excess,
                                      dt_isobolograms = dt_isobolograms,
                                      drug1_name = drug1_name,
                                      drug2_name = drug2_name,
                                      cl_name = cl_name,
                                      normalization_type = "AB"),
               "is not declared by the experiment type")
  expect_error(plot_combination_index(dt_excess = dt_excess,
                                      dt_isobolograms = dt_isobolograms,
                                      drug1_name = drug1_name,
                                      drug2_name = drug2_name,
                                      cl_name = cl_name,
                                      iso_levels = NULL),
               "Assertion on 'iso_levels' failed: Must be of type 'character', not 'NULL'")
})

test_that("transform_log_conc places a lone zero dose", {
  expect_equal(transform_log_conc(c(0, 0)), c(0, 0))
  expect_equal(transform_log_conc(c(0, 1)), c(-0.5, 0))
  expect_equal(transform_log_conc(c(0, 0.1, 1)), c(-2, -1, 0))
})

test_that("heatmap_combo_with_isoref works as expected", {
  cl_name <- "cellline_BC"
  drug1_name <- "drug_001"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_isobolograms <- gDRutils::convert_se_assay_to_dt(se, "isobolograms")

  plt_1 <- heatmap_combo_with_isoref(dt_excess,
                                     dt_isobolograms,
                                     drug1_name,
                                     drug2_name,
                                     cl_name)
  expect_is(plt_1, "gg")
  expect_true(grepl("GR", plt_1[["labels"]][["fill"]]))
  expect_true(grepl(cl_name, plt_1[["labels"]][["title"]]))
  expect_true(any(grepl(drug1_name, plt_1[["labels"]][["y"]])))
  expect_true(any(grepl(drug2_name, plt_1[["labels"]][["x"]])))

  normalization_type <- "RV"
  iso_lvl <- c("0.2", "0.4")
  ls_col <- c("#003366", "#FFFAFA", "#FF8800")
  plt_2 <- heatmap_combo_with_isoref(dt_excess,
                                     dt_isobolograms,
                                     drug1_name,
                                     drug2_name,
                                     cl_name,
                                     normalization_type = normalization_type,
                                     iso_levels = iso_lvl,
                                     colors_vec = ls_col)
  expect_is(plt_2, "gg")
  expect_true(grepl(normalization_type, plt_2[["labels"]][["fill"]]))
  expect_true(all(ls_col %in% plt_2[["plot_env"]][["hm_color_palette"]]))
  expect_equal(NROW(unique(ggplot2::ggplot_build(plt_2)[["data"]][[2]][["colour"]])),
               NROW(iso_lvl))

  plt_3 <- heatmap_combo_with_isoref(dt_excess,
                                     dt_isobolograms,
                                     drug1_name,
                                     drug2_name,
                                     cl_name,
                                     normalization_type = normalization_type,
                                     iso_levels = NULL,
                                     colors_vec = ls_col)
  expect_is(plt_3, "gg")
  expect_true(grepl(normalization_type, plt_3[["labels"]][["fill"]]))
  expect_true(all(ls_col %in% plt_3[["plot_env"]][["hm_color_palette"]]))
  expect_length(ggplot2::ggplot_build(plt_3)[["data"]], 1) # no isoline data

  # only the untreated point, one row per normalization type: nothing to plot
  dt_excess_ <- dt_excess[DrugName == drug1_name & DrugName_2 == drug2_name &
                            CellLineName == cl_name & Concentration == 0 & Concentration_2 == 0]
  plt_4 <- heatmap_combo_with_isoref(dt_excess_,
                                     dt_isobolograms,
                                     drug1_name,
                                     drug2_name,
                                     cl_name)
  expect_is(plt_4, "gg")
  expect_true(grepl(cl_name, plt_4[["labels"]][["title"]]))
  expect_true(grepl(drug1_name, plt_4[["labels"]][["y"]]))
  expect_true(grepl(drug2_name, plt_4[["labels"]][["x"]]))
  expect_length(ggplot2::ggplot_build(plt_4)[["data"]][[1]], 0) # no excess data

  plt_5 <- heatmap_combo_with_isoref(dt_excess,
                                     dt_isobolograms,
                                     drug1_name,
                                     drug2_name,
                                     cl_name,
                                     metric = "hsa_excess")
  expect_is(plt_5, "gg")
  expect_true(grepl(drug1_name, plt_5[["labels"]][["y"]]))
  expect_true(grepl(drug2_name, plt_5[["labels"]][["x"]]))
  expect_true(grepl("HSA Excess GR", plt_5[["labels"]][["fill"]]))
  expect_true(grepl("GR", plt_5[["labels"]][["linetype"]]))
  expect_length(names(plt_5[["guides"]][["guides"]]), NROW(c("fill", "linetype", "colour")))

  col_vec_iso <- c("0.25" = "darkcyan", "0.75" = "darkblue")
  plt_6 <- heatmap_combo_with_isoref(dt_excess,
                                     dt_isobolograms,
                                     drug1_name,
                                     drug2_name,
                                     cl_name,
                                     metric = "hsa_excess",
                                     iso_levels = c("0.25", "0.75"),
                                     colors_vec_iso = col_vec_iso,
                                     swap_axes = TRUE)
  expect_is(plt_6, "gg")
  expect_true(grepl(drug1_name, plt_6[["labels"]][["x"]]))
  expect_true(grepl(drug2_name, plt_6[["labels"]][["y"]]))
  expect_true(grepl("HSA Excess GR", plt_6[["labels"]][["fill"]]))
  expect_true(grepl("Iso Levels", plt_6[["labels"]][["colour"]]))
  expect_length(names(plt_6[["guides"]][["guides"]]), NROW(c("fill", "linetype", "colour")))
  expect_equal(unique(ggplot2::ggplot_build(plt_6)[["data"]][[2]][["colour"]]),
               unname(col_vec_iso))

  # scenario: iso_level column is a factor
  dt_isobolograms_factor <- data.table::copy(dt_isobolograms)
  dt_isobolograms_factor[["iso_level"]] <- factor(dt_isobolograms_factor[["iso_level"]])
  plt_7 <- heatmap_combo_with_isoref(dt_excess,
                                     dt_isobolograms_factor,
                                     drug1_name,
                                     drug2_name,
                                     cl_name,
                                     normalization_type = normalization_type,
                                     iso_levels = iso_lvl,
                                     colors_vec = ls_col)
  expect_equal(plt_7[["scales"]][["get_scales"]]("colour")[["labels"]],
               plt_2[["scales"]][["get_scales"]]("colour")[["labels"]])

  # scenario: DrugName/DrugName_2/CellLineName columns are factors
  dt_excess_factor <- data.table::copy(dt_excess)
  dt_excess_factor[["DrugName"]] <- factor(dt_excess_factor[["DrugName"]])
  dt_excess_factor[["DrugName_2"]] <- factor(dt_excess_factor[["DrugName_2"]])
  dt_excess_factor[["CellLineName"]] <- factor(dt_excess_factor[["CellLineName"]])
  plt_8 <- heatmap_combo_with_isoref(dt_excess_factor,
                                     dt_isobolograms,
                                     drug1_name,
                                     drug2_name,
                                     cl_name)
  expect_is(plt_8, "gg")
  expect_true(grepl(cl_name, plt_8[["labels"]][["title"]]))

  plt_1_swap_axes <- heatmap_combo_with_isoref(dt_excess,
                                               dt_isobolograms,
                                               drug1_name,
                                               drug2_name,
                                               cl_name,
                                               swap_axes = TRUE)

  expect_equal(plt_1_swap_axes[["labels"]][["x"]], plt_1[["labels"]][["y"]])
  expect_equal(plt_1_swap_axes[["labels"]][["y"]], plt_1[["labels"]][["x"]])
  expect_equal(plt_1_swap_axes[["data"]][["pos_y"]], plt_1[["data"]][["pos_x"]])
  expect_equal(plt_1_swap_axes[["data"]][["pos_x"]], plt_1[["data"]][["pos_y"]])
  expect_equal(plt_1_swap_axes[["data"]][["smooth"]], plt_1[["data"]][["smooth"]])
})

test_that("heatmap_combo_with_isoref_panel works as expected", {
  cl_names <-
    c("cellline_AA", "cellline_EA", "cellline_IB", "cellline_MC", "cellline_BC", "cellline_FD")
  drug1_name <- "drug_001"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_isobolograms <- gDRutils::convert_se_assay_to_dt(se, "isobolograms")

  plt_common <- heatmap_combo_with_isoref_panel(dt_excess,
                                                dt_isobolograms,
                                                drug1_name,
                                                drug2_name,
                                                cl_names,
                                                iso_levels = c("-0.25", "0.25"))

  dt_excess_2 <- data.table::copy(dt_excess)
  dt_excess_2[CellLineName %in% cl_names[1:2], Concentration := Concentration / 10]
  plt_independent <- heatmap_combo_with_isoref_panel(dt_excess_2,
                                                     dt_isobolograms,
                                                     drug1_name,
                                                     drug2_name,
                                                     cl_names,
                                                     iso_levels = c("-0.25", "0.25"))
  expect_is(plt_common, "gg")
  expect_is(plt_independent, "gg")
  expect_error(expect_identical(plt_common, plt_independent))
  expect_length(plt_common@layers, NROW(c("geom_tile", "geom_path")))
  expect_true(length(plt_independent@layers) >= 1)
  expect_length(plt_common@labels, NROW(c("colour", "linetype", "x", "y", "fill", "title")))
  expect_true(length(plt_independent@labels) >= 0)

  # scenario: DrugName/DrugName_2 columns are factors
  dt_excess_factor <- data.table::copy(dt_excess)
  dt_excess_factor[["DrugName"]] <- factor(dt_excess_factor[["DrugName"]])
  dt_excess_factor[["DrugName_2"]] <- factor(dt_excess_factor[["DrugName_2"]])
  plt_factor <- heatmap_combo_with_isoref_panel(dt_excess_factor,
                                                dt_isobolograms,
                                                drug1_name,
                                                drug2_name,
                                                cl_names,
                                                iso_levels = c("-0.25", "0.25"))
  expect_is(plt_factor, "gg")
})

test_that("heatmap_combo_with_isoref_panel_common works as expected", {
  cl_names <-
    c("cellline_AA", "cellline_EA", "cellline_IB", "cellline_MC", "cellline_BC", "cellline_FD")
  drug1_name <- "drug_001"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_isobolograms <- gDRutils::convert_se_assay_to_dt(se, "isobolograms")

  plt_1 <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                  dt_isobolograms,
                                                  drug1_name,
                                                  drug2_name,
                                                  cl_names)
  expect_is(plt_1, "gg")
  expect_true(grepl(drug1_name, plt_1[["labels"]][["y"]]))
  expect_true(grepl(drug2_name, plt_1[["labels"]][["x"]]))
  expect_length(plt_1[["layers"]], 2)
  expect_true(grepl(drug1_name, plt_1[["labels"]][["title"]]))
  expect_true(grepl(drug2_name, plt_1[["labels"]][["title"]]))
  expect_equal(plt_1[["labels"]][["fill"]], "Smooth GR")
  expect_equal(plt_1[["labels"]][["colour"]], "Iso Levels")
  expect_equal(plt_1[["labels"]][["linetype"]], "GR")


  plt_2_nonexisten <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                             dt_isobolograms,
                                                             drug1_name,
                                                             drug2_name,
                                                             cl_names = "cellline_XX")
  expect_is(plt_2_nonexisten, "gg")
  expect_length(unique(ggplot2::ggplot_build(plt_2_nonexisten)$data[[1]]$PANEL),
                NROW(unique(dt_excess[["CellLineName"]])))

  plt_2_NULL <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                       dt_isobolograms,
                                                       drug1_name,
                                                       drug2_name,
                                                       cl_names = NULL)
  expect_is(plt_2_nonexisten, "gg")
  expect_length(unique(ggplot2::ggplot_build(plt_2_nonexisten)$data[[1]]$PANEL),
                NROW(unique(dt_excess[["CellLineName"]])))

  cl_names_NA <- c("cellline_AA", "cellline_XX")
  plt_3 <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                  dt_isobolograms,
                                                  drug1_name,
                                                  drug2_name,
                                                  cl_names = cl_names_NA)

  expect_is(plt_3, "gg")
  expect_length(unique(ggplot2::ggplot_build(plt_3)$data[[1]]$PANEL),
                NROW(intersect(cl_names_NA, unique(dt_excess[["CellLineName"]]))))

  normalization_type <- "RV"
  plt_4 <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                  dt_isobolograms,
                                                  drug1_name,
                                                  drug2_name,
                                                  cl_names,
                                                  normalization_type = normalization_type,
                                                  iso_levels = NULL,
                                                  colors_vec = c("#003366", "#FFFAFA", "#FF8800"))
  expect_is(plt_4, "gg")
  expect_true(grepl(drug1_name, plt_4[["labels"]][["y"]]))
  expect_true(grepl(drug2_name, plt_4[["labels"]][["x"]]))
  expect_length(plt_4[["layers"]], 1) # without isoline
  expect_true(grepl(drug1_name, plt_4[["labels"]][["title"]]))
  expect_true(grepl(drug2_name, plt_4[["labels"]][["title"]]))
  expect_equal(plt_4[["labels"]][["fill"]], "Smooth RV")
  expect_equal(plt_4[["labels"]][["colour"]], NULL)
  expect_equal(plt_4[["labels"]][["linetype"]], NULL)
  expect_true(any(grepl("#003366", plt_4[["plot_env"]][["hm_color_palette"]])))
  expect_true(any(grepl("#FF8800", plt_4[["plot_env"]][["hm_color_palette"]])))

  plt_5 <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                  dt_isobolograms,
                                                  drug1_name,
                                                  drug2_name,
                                                  cl_names,
                                                  metric = "hsa_excess",
                                                  swap_axes = TRUE)
  expect_is(plt_5, "gg")
  expect_true(grepl(drug2_name, plt_5[["labels"]][["y"]]))
  expect_true(grepl(drug1_name, plt_5[["labels"]][["x"]]))
  expect_length(plt_5[["layers"]], 2)
  expect_true(grepl(drug1_name, plt_5[["labels"]][["title"]]))
  expect_true(grepl(drug2_name, plt_5[["labels"]][["title"]]))
  expect_equal(plt_5[["labels"]][["fill"]], "HSA Excess GR")
  expect_equal(plt_5[["labels"]][["colour"]], "Iso Levels")
  expect_equal(plt_5[["labels"]][["linetype"]], "GR")

  plt_1_swap_axes <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                            dt_isobolograms,
                                                            drug1_name,
                                                            drug2_name,
                                                            cl_names,
                                                            swap_axes = TRUE)

  expect_equal(plt_1_swap_axes[["labels"]][["x"]], plt_1[["labels"]][["y"]])
  expect_equal(plt_1_swap_axes[["labels"]][["y"]], plt_1[["labels"]][["x"]])
  expect_equal(plt_1_swap_axes[["data"]][["pos_y"]], plt_1[["data"]][["pos_x"]])
  expect_equal(plt_1_swap_axes[["data"]][["pos_x"]], plt_1[["data"]][["pos_y"]])
  expect_equal(plt_1_swap_axes[["data"]][["smooth"]], plt_1[["data"]][["smooth"]])

  dt_excess_2 <- data.table::copy(dt_excess)
  dt_excess_2[CellLineName %in% cl_names[1:2], Concentration := Concentration / 10]
  expect_error({
    plt_6 <- heatmap_combo_with_isoref_panel_common(dt_excess_2,
                                                    dt_isobolograms,
                                                    drug1_name,
                                                    drug2_name,
                                                    cl_names)
  }, "Concentration values for drug 1 are not common for all selected cell lines.")

  plt_7 <- heatmap_combo_with_isoref_panel_common(dt_excess,
                                                  dt_isobolograms,
                                                  drug1_name,
                                                  drug2_name,
                                                  cl_names,
                                                  normalization_type = "GR",
                                                  iso_levels = c("-0.2", "0.5", "0.99"))

  expect_is(plt_7, "gg")
  expect_length(plt_7[["layers"]], 2)
  expect_true(grepl(drug1_name, plt_7[["labels"]][["title"]]))
  expect_true(grepl(drug2_name, plt_7[["labels"]][["title"]]))
  expect_equal(plt_7[["labels"]][["fill"]], "Smooth GR")
  expect_equal(plt_7[["labels"]][["colour"]], "Iso Levels")
  expect_equal(plt_7[["labels"]][["linetype"]], "GR")
  expect_length(unique(ggplot2::ggplot_build(plt_7)[["data"]][[2]][["colour"]]), 2) # only "-0.2" & "0.5"

  # scenario: DrugName/DrugName_2 columns are factors
  dt_excess_factor <- data.table::copy(dt_excess)
  dt_excess_factor[["DrugName"]] <- factor(dt_excess_factor[["DrugName"]])
  dt_excess_factor[["DrugName_2"]] <- factor(dt_excess_factor[["DrugName_2"]])
  plt_8 <- heatmap_combo_with_isoref_panel_common(dt_excess_factor,
                                                  dt_isobolograms,
                                                  drug1_name,
                                                  drug2_name,
                                                  cl_names)
  expect_is(plt_8, "gg")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = unlist(dt_excess),
                                                      dt_isobolograms = dt_isobolograms,
                                                      drug1_name = drug1_name,
                                                      drug2_name = drug2_name,
                                                      cl_names = cl_names),
               "Assertion on 'dt_excess' failed: Must be a data.table")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = dt_excess,
                                                      dt_isobolograms = unlist(dt_isobolograms),
                                                      drug1_name = drug1_name,
                                                      drug2_name = drug2_name,
                                                      cl_names = cl_names),
               "Assertion on 'dt_isobolograms' failed: Must be a data.table")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = dt_excess,
                                                      dt_isobolograms = dt_isobolograms,
                                                      drug1_name = 1,
                                                      drug2_name = drug2_name,
                                                      cl_names = cl_names),
               "Assertion on 'drug1_name' failed: Must be of type 'string'")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = dt_excess,
                                                      dt_isobolograms = dt_isobolograms,
                                                      drug1_name = drug1_name,
                                                      drug2_name = "drug_XX",
                                                      cl_names = cl_names),
               "Assertion on 'drug2_name' failed: Must be element of set")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = dt_excess,
                                                      dt_isobolograms = dt_isobolograms,
                                                      drug1_name = drug1_name,
                                                      drug2_name = drug2_name,
                                                      cl_names = 1),
               "Assertion on 'cl_names' failed: Must be of type 'character'")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = dt_excess,
                                                      dt_isobolograms = dt_isobolograms,
                                                      drug1_name = drug1_name,
                                                      drug2_name = drug2_name,
                                                      cl_names = cl_names,
                                                      normalization_type = "XX"),
               "is not declared by the experiment type")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = dt_excess,
                                                      dt_isobolograms = dt_isobolograms,
                                                      drug1_name = drug1_name,
                                                      drug2_name = drug2_name,
                                                      cl_names = cl_names,
                                                      iso_levels = LETTERS[seq_len(6)]),
               "`iso_levels` must be a valid numeric value")

  expect_error(heatmap_combo_with_isoref_panel_common(dt_excess = dt_excess,
                                                      dt_isobolograms = dt_isobolograms,
                                                      drug1_name = drug1_name,
                                                      drug2_name = drug2_name,
                                                      cl_names = cl_names,
                                                      no_breaks = "10"),
               "Assertion on 'no_breaks' failed: Must be of type 'single integerish value'")
})

test_that("heatmap_combo_with_isoref_panel_independent works as expected", {
  cl_names <-
    c("cellline_AA", "cellline_EA", "cellline_IB", "cellline_MC", "cellline_BC", "cellline_FD")
  drug1_name <- "drug_001"
  drug2_name <- "drug_026"

  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_excess <- gDRutils::convert_se_assay_to_dt(se, "excess")
  dt_excess[CellLineName %in% cl_names[1:2], Concentration := Concentration / 10]
  dt_isobolograms <- gDRutils::convert_se_assay_to_dt(se, "isobolograms")

  plt_1 <- heatmap_combo_with_isoref_panel_independent(dt_excess,
                                                       dt_isobolograms,
                                                       drug1_name,
                                                       drug2_name,
                                                       cl_names)
  expect_is(plt_1, "gg")

  plt_2 <- heatmap_combo_with_isoref_panel_independent(dt_excess,
                                                       dt_isobolograms,
                                                       drug1_name,
                                                       drug2_name,
                                                       cl_names,
                                                       swap_axes = TRUE)
  expect_is(plt_2, "gg")

  plt_3_all <- heatmap_combo_with_isoref_panel_independent(dt_excess,
                                                           dt_isobolograms,
                                                           drug1_name,
                                                           drug2_name,
                                                           cl_names = unique(dt_excess[["CellLineName"]]))
  plt_3_null <- heatmap_combo_with_isoref_panel_independent(dt_excess,
                                                            dt_isobolograms,
                                                            drug1_name,
                                                            drug2_name,
                                                            cl_names = NULL)
  expect_equal(plt_3_all, plt_3_null)

  plt_4 <- heatmap_combo_with_isoref_panel_independent(dt_excess,
                                                       dt_isobolograms,
                                                       drug1_name,
                                                       drug2_name,
                                                       cl_names,
                                                       normalization_type = "GR",
                                                       iso_levels = c("-0.2", "0.5", "0.8", "0.99"))

  # iso_levels with no match in dt_isobolograms should not crash (fallback to first plot)
  plt_no_iso <- heatmap_combo_with_isoref_panel_independent(dt_excess,
                                                            dt_isobolograms,
                                                            drug1_name,
                                                            drug2_name,
                                                            cl_names,
                                                            iso_levels = "0.9999")
  expect_is(plt_no_iso, "gg")

  # scenario: DrugName/DrugName_2 columns are factors
  dt_excess_factor <- data.table::copy(dt_excess)
  dt_excess_factor[["DrugName"]] <- factor(dt_excess_factor[["DrugName"]])
  dt_excess_factor[["DrugName_2"]] <- factor(dt_excess_factor[["DrugName_2"]])
  plt_5 <- heatmap_combo_with_isoref_panel_independent(dt_excess_factor,
                                                       dt_isobolograms,
                                                       drug1_name,
                                                       drug2_name,
                                                       cl_names)
  expect_is(plt_5, "gg")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = unlist(dt_excess),
                                                           dt_isobolograms = dt_isobolograms,
                                                           drug1_name = drug1_name,
                                                           drug2_name = drug2_name,
                                                           cl_names = cl_names),
               "Assertion on 'dt_excess' failed: Must be a data.table")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = dt_excess,
                                                           dt_isobolograms = unlist(dt_isobolograms),
                                                           drug1_name = drug1_name,
                                                           drug2_name = drug2_name,
                                                           cl_names = cl_names),
               "Assertion on 'dt_isobolograms' failed: Must be a data.table")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = dt_excess,
                                                           dt_isobolograms = dt_isobolograms,
                                                           drug1_name = 1,
                                                           drug2_name = drug2_name,
                                                           cl_names = cl_names),
               "Assertion on 'drug1_name' failed: Must be of type 'string'")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = dt_excess,
                                                           dt_isobolograms = dt_isobolograms,
                                                           drug1_name = drug1_name,
                                                           drug2_name = "drug_XX",
                                                           cl_names = cl_names),
               "Assertion on 'drug2_name' failed: Must be element of set")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = dt_excess,
                                                           dt_isobolograms = dt_isobolograms,
                                                           drug1_name = drug1_name,
                                                           drug2_name = drug2_name,
                                                           cl_names = 1),
               "Assertion on 'cl_names' failed: Must be of type 'character'")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = dt_excess,
                                                           dt_isobolograms = dt_isobolograms,
                                                           drug1_name = drug1_name,
                                                           drug2_name = drug2_name,
                                                           cl_names = cl_names,
                                                           normalization_type = "XX"),
               "is not declared by the experiment type")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = dt_excess,
                                                           dt_isobolograms = dt_isobolograms,
                                                           drug1_name = drug1_name,
                                                           drug2_name = drug2_name,
                                                           cl_names = cl_names,
                                                           iso_levels = LETTERS[seq_len(6)]),
               "`iso_levels` must be a valid numeric value")

  expect_error(heatmap_combo_with_isoref_panel_independent(dt_excess = dt_excess,
                                                           dt_isobolograms = dt_isobolograms,
                                                           drug1_name = drug1_name,
                                                           drug2_name = drug2_name,
                                                           cl_names = cl_names,
                                                           no_breaks = "10"),
               "Assertion on 'no_breaks' failed: Must be of type 'single integerish value'")
})

test_that("prep_hm_limits works as expected", {
  vec <- c(1.0089, 0.9806, 0.1174, -0.1657, -0.2826)
  # GR smooth
  expect_equal(prep_hm_limits(vec), c(-0.2826, 1.0089))
  # RV smooth
  expect_equal(prep_hm_limits(vec, normalization_type = "RV"), c(0, 1.0089))

  # GR smooth symmetric
  expect_equal(prep_hm_limits(vec, symmetric = TRUE), c(-1.0089, 1.0089))
  # RV smooth symmetric
  expect_equal(prep_hm_limits(vec, normalization_type = "RV", symmetric = TRUE), c(-1.0089, 1.0089))

  # excess, e.g. hsa_excess
  vec <- c(-0.1016, -0.0647, 0.0021, 0.0328, 0.6824)
  expect_equal(prep_hm_limits(vec, scale_type = "excess"), c(-0.25, 0.6824))
  # excess symmetric
  expect_equal(prep_hm_limits(vec, scale_type = "excess", symmetric = TRUE), c(-0.6824, 0.6824))

  # excess, e.g. bliss_excess
  vec <- c(-0.2651, -0.1289, 0.0051, 0.0202, 0.0394)
  expect_equal(prep_hm_limits(vec, scale_type = "excess"), c(-0.2651, 0.25))
  # excess symmetric
  expect_equal(prep_hm_limits(vec, scale_type = "excess", symmetric = TRUE), c(-0.2651, 0.2651))

  expect_error(prep_hm_limits(LETTERS[1:5]),
               "Assertion on 'num_vec' failed: Must be of type 'numeric'")
  expect_error(prep_hm_limits(vec, scale_type = "str"),
               "Assertion on 'scale_type' failed: Must be element of set")
  expect_error(prep_hm_limits(vec, normalization_type = "str"),
               "Assertion on 'normalization_type' failed: Must be element of set")
})

test_that("prep_hm_limits returns the fixed bounds for input without finite values", {
  for (vec in list(c(NA, Inf, -Inf), NA_real_, c(Inf, Inf), numeric(0))) {
    # smooth
    expect_silent(lim <- prep_hm_limits(vec))
    expect_equal(lim, c(0, 1))
    expect_equal(prep_hm_limits(vec, normalization_type = "RV"), c(0, 1))
    expect_equal(prep_hm_limits(vec, symmetric = TRUE), c(-1, 1))
    # excess
    expect_silent(lim <- prep_hm_limits(vec, scale_type = "excess"))
    expect_equal(lim, c(-0.25, 0.25))
    expect_equal(prep_hm_limits(vec, scale_type = "excess", symmetric = TRUE), c(-0.25, 0.25))
  }

  # a single finite value is still used
  expect_equal(prep_hm_limits(c(NA, 1.5, Inf)), c(0, 1.5))
  expect_equal(prep_hm_limits(c(NA, -0.6, -Inf), scale_type = "excess"), c(-0.6, 0.25))
})

test_that("HM_LIMITS setting holds the fixed bounds of the combo heatmaps", {
  hm_limits <- .get_setting("HM_LIMITS")
  expect_type(hm_limits, "list")
  expect_setequal(names(hm_limits), c("SMOOTH_MIN", "SMOOTH_MAX", "SMOOTH_CAP", "EXCESS_ABS_MIN"))
  expect_equal(hm_limits$SMOOTH_MIN, 0)
  expect_equal(hm_limits$SMOOTH_MAX, 1)
  expect_equal(hm_limits$SMOOTH_CAP, 1.1)
  expect_equal(hm_limits$EXCESS_ABS_MIN, 0.25)

  # the bounds of prep_hm_limits follow the setting
  expect_equal(prep_hm_limits(c(0.2, 0.5)), c(hm_limits$SMOOTH_MIN, hm_limits$SMOOTH_MAX))
  expect_equal(prep_hm_limits(c(-0.01, 0.01), scale_type = "excess"),
               c(-hm_limits$EXCESS_ABS_MIN, hm_limits$EXCESS_ABS_MIN))
})

test_that("transform_log_conc works as expected", {
  vec <- c(0, 0.003, 0.01, 0.03)
  result <- log10(vec)
  result[1] <- result[2] + (result[2] - result[3])
  expect_equal(transform_log_conc(vec), result)
  expect_equal(transform_log_conc(vec), result)

  expect_equal(transform_log_conc(c(0, 0.001)), c(-3.5, -3.0))

  expect_error(transform_log_conc(LETTERS[seq_len(5)]),
               "Assertion on 'conc_vec' failed: Must be of type 'numeric'")
  expect_error(transform_log_conc(-1:2),
               "Assertion on 'conc_vec' failed: Element 1 is not >= 0")
})

test_that(".get_tile_size works as expected", {
  res_1 <- .get_tile_size(c(-0.35, 0, 0.349, 0.7))
  expect_equal(res_1, 0.351)

  res_2 <- .get_tile_size(c(0.349, 0.7, -0.35, 0))
  expect_equal(res_1, res_2)

  res_3 <- .get_tile_size(c(0.349, 0.7))
  expect_equal(res_3, 0.351)

  res_4 <- .get_tile_size(c(0.349))
  expect_equal(res_4, 0.5)

  res_5 <- .get_tile_size(c(0.349, 0.349))
  expect_equal(res_5, 0.5)

  res_6 <- .get_tile_size(c(0.349, 0.7, -0.35, 0, -0.35, 0))
  expect_equal(res_6, 0.351)

  res_7 <- .get_tile_size(c(0.5, 0.75, NA))
  expect_equal(res_7, 0.25)
  expect_error(.get_tile_size(c("0.5", "0.75")),
               "Assertion on 'pos_vec' failed: Must be of type 'numeric'")
})

test_that(".get_iso_colors works as expected", {
  json_path <- system.file(package = "gDRplots", "settings.json")
  s <- gDRutils::get_settings_from_json(json_path = json_path)
  ls_iso_p <- s$ISOLINE_PALETTE

  ls_iso_lvl <- c("0.25", "0.5", "0.75")
  res <- .get_iso_colors(ls_iso_lvl)
  ls_col <- grDevices::colorRampPalette(ls_iso_p)(2 * NROW(ls_iso_lvl))
  expect_length(res, NROW(ls_iso_lvl))
  expect_named(res, ls_iso_lvl)
  expect_true(all(res %in% ls_col))

  expect_error(.get_iso_colors(c(0.5, 0.75)),
               "Assertion on 'iso_levels' failed: Must be of type 'character'")
})

test_that(".get_smooth_palette works as expected", {
  json_path <- system.file(package = "gDRplots", "settings.json")
  s <- gDRutils::get_settings_from_json(json_path = json_path)
  ls_smooth <- s$SMOOTH_PALETTE

  no_br <- 25
  res <- .get_smooth_palette(no_br)
  ls_col <- grDevices::colorRampPalette(ls_smooth)(no_br)
  expect_length(res, NROW(ls_col))
  expect_true(all(res %in% ls_col))

  expect_error(.get_smooth_palette("all"),
               "Assertion on 'no_breaks' failed: Must be of type 'single integerish value'")
  expect_error(.get_smooth_palette(0),
               "Assertion on 'no_breaks' failed: Element 1 is not >= 2.")
})

test_that(".get_excess_palette works as expected", {
  json_path <- system.file(package = "gDRplots", "settings.json")
  s <- gDRutils::get_settings_from_json(json_path = json_path)
  ls_excess <- s$EXCESS_PALETTE

  no_br <- 2
  res <- .get_excess_palette(no_br)
  ls_col <- grDevices::colorRampPalette(ls_excess)(no_br)
  expect_length(res, NROW(ls_col))
  expect_true(all(res %in% ls_col))

  expect_error(.get_excess_palette("all"),
               "Assertion on 'no_breaks' failed: Must be of type 'single integerish value'")
  expect_error(.get_excess_palette(1),
               "Assertion on 'no_breaks' failed: Element 1 is not >= 2.")
})

test_that(".get_combo_panel_type works as expected", {
  ls_vec_conc_1 <- list(
    c(0.000000000, 0.001524158, 0.004370000, 0.013200000,
      0.039800000, 0.120000000, 0.363000000, 1.100000000,
      3.310000000, 10.000000000),
    c(0.000000000, 0.001524158, 0.004370000, 0.013200000,
      0.039800000, 0.120000000, 0.363000000, 1.100000000,
      3.310000000)
  )
  expect_equal(.get_combo_panel_type(ls_vec_conc_1), "common")

  ls_vec_conc_2 <- list(
    c(0.000000, 0.000132, 0.000398, 0.001200, 0.003630,
      0.011000, 0.033100, 0.100000),
    c(0.00000, 0.00132, 0.00398, 0.01200, 0.03630, 0.11000, 0.33100, 1.00000)
  )
  expect_equal(.get_combo_panel_type(ls_vec_conc_2), "independent")

  ls_vec_conc_3 <- list(
    c(0.000000, 0.000100, 0.000316, 0.001000, 0.003160,
      0.010000, 0.031600, 0.100000, 0.316000, 1.000000),
    c(0.00000, 0.00100, 0.00316, 0.01000, 0.03160,
      0.10000, 0.31600, 1.00000, 3.16000, 10.00000)
  )
  expect_equal(.get_combo_panel_type(ls_vec_conc_3), "independent")

  ls_vec_conc_4 <- list(
    c(0.000000000, 0.000762079, 0.002180000, 0.006590000, 0.019900000,
      0.060100000, 0.182000000, 0.548000000, 1.660000000, 5.000000000),
    c(0.000000000, 0.000762079, 0.002180000, 0.006590000, 0.019900000,
      0.060100000, 0.182000000, 1.660000000, 5.000000000),
    c(0.000000000, 0.000762079, 0.006590000, 0.019900000, 0.060100000,
      0.182000000, 0.548000000, 1.660000000, 5.000000000)
  )
  expect_equal(.get_combo_panel_type(ls_vec_conc_4), "common")

  # most cell lines have the full grid, two cell lines miss one row
  # (in the middle and at the end)
  full_grid <- c(0, 0.0125, 0.0254, 0.0507, 0.101, 0.202, 0.403, 0.804, 1.6, 3.2)
  ls_vec_conc_5 <- list(full_grid, full_grid[-8], full_grid[-10])
  expect_equal(.get_combo_panel_type(ls_vec_conc_5), "common")


  expect_error(.get_combo_panel_type(unlist(ls_vec_conc_1)),
               "Assertion on 'ls_vec_conc' failed: Must be of type 'list'")
  expect_error(.get_combo_panel_type(list(c(0, 0.01, 0.1, 1), c("0", "0.01", "0.1", "1"))),
               "Must be a list with numeric vectors.")
})

# the labels of the two concentration axes
heatmap_unit_tables <- function(by_drug = NULL, unit = "uM") {
  se <- gDRutils::get_synthetic_data("combo_matrix")[[combo_name]]
  get_unit_tables(se, c("excess", "isobolograms"), unit = unit, by_drug = by_drug)
}
axis_labels <- function(plt) c(y = plt[["labels"]][["y"]], x = plt[["labels"]][["x"]])
# the labels of every heatmap of a list of plots, as a matrix with the y label and the x label in the rows
list_axis_labels <- function(plts) vapply(plts, axis_labels, character(2))

test_that("heatmap_combo_metrics labels each axis with the unit of its own drug", {
  dt <- heatmap_unit_tables(by_drug = c(G00011 = "nM", G00026 = "mg/mL"))
  cl_name <- "cellline_FD"
  call_plot <- function(dt_excess = dt$excess, ...) {
    heatmap_combo_metrics(dt_excess, dt$isobolograms, "drug_011", "drug_026", cl_name, ...)
  }

  # drug 1 is on the y-axis and drug 2 on the x-axis, and the other way round with swap_axes
  expect_identical(axis_labels(call_plot()), c(y = "drug_011 [nM]", x = "drug_026 [mg/mL]"))
  expect_identical(axis_labels(call_plot(swap_axes = TRUE)), c(y = "drug_026 [mg/mL]", x = "drug_011 [nM]"))

  # the same unit for both, the default unit, other metrics
  same <- heatmap_unit_tables(unit = "pM")
  expect_identical(axis_labels(call_plot(same$excess)), c(y = "drug_011 [pM]", x = "drug_026 [pM]"))
  micro <- heatmap_unit_tables()
  expect_identical(axis_labels(call_plot(micro$excess)),
                   c(y = "drug_011 [\U00B5M]", x = "drug_026 [\U00B5M]"))
  expect_identical(axis_labels(call_plot(metric = "hsa_excess")), c(y = "drug_011 [nM]", x = "drug_026 [mg/mL]"))

  # the heatmap is the one of the table without the unit columns
  expect_identical(ggplot2::ggplot_build(call_plot())$data,
                   ggplot2::ggplot_build(call_plot(drop_unit_columns(dt$excess)))$data)

  # a drug without rows in the pair is not looked up: only the rows of the pair give the units
  other <- heatmap_unit_tables(by_drug = c(G00011 = "nM", G00026 = "mg/mL", G00001 = "pM"))
  expect_identical(axis_labels(call_plot(other$excess)), c(y = "drug_011 [nM]", x = "drug_026 [mg/mL]"))
})

test_that("heatmap_combo_metrics plots micromolar for a table without unit columns and refuses two units", {
  dt <- heatmap_unit_tables(by_drug = c(G00011 = "nM", G00026 = "mg/mL"))
  cl_name <- "cellline_FD"
  no_units <- drop_unit_columns(dt$excess)

  local_units_warning_reset()
  call_plot <- function(dt_excess) {
    heatmap_combo_metrics(dt_excess, dt$isobolograms, "drug_011", "drug_026", cl_name)
  }
  expect_true(inherits(get_first_warning(call_plot(no_units)), "gDRplots_units_assumed"))
  expect_identical(axis_labels(suppressWarnings(call_plot(no_units))),
                   c(y = "drug_011 [\U00B5M]", x = "drug_026 [\U00B5M]"))
  expect_warning(call_plot(no_units), NA)

  # the concentrations of drug 2 in two units have no axis
  mixed <- data.table::copy(dt$excess)
  mixed[DrugName_2 == "drug_026" & Concentration_2 > 0.5, Concentration_2_unit := "uM"]
  expect_error(call_plot(mixed), "convert_concentration")
  expect_error(call_plot(mixed), class = "gDRplots_mixed_units")
})

test_that("heatmap_combo_metrics_panel labels the heatmaps with the units of the drugs", {
  dt <- heatmap_unit_tables(by_drug = c(G00011 = "nM", G00026 = "mg/mL"))
  cl_name <- "cellline_FD"
  call_panel <- function(...) {
    heatmap_combo_metrics_panel(dt$excess, dt$isobolograms, "drug_011", "drug_026", cl_name, as_list = TRUE, ...)
  }

  heatmaps <- function(plts) plts[names(plts) != "iso_compare"]
  plts <- heatmaps(call_panel())
  expect_gt(length(plts), 0)
  expect_true(all(list_axis_labels(plts)["y", ] == "drug_011 [nM]"))
  expect_true(all(list_axis_labels(plts)["x", ] == "drug_026 [mg/mL]"))
  plts <- heatmaps(call_panel(swap_axes = TRUE))
  expect_true(all(list_axis_labels(plts)["y", ] == "drug_026 [mg/mL]"))
  expect_true(all(list_axis_labels(plts)["x", ] == "drug_011 [nM]"))

  # the panel as a whole
  expect_is(heatmap_combo_metrics_panel(dt$excess, dt$isobolograms, "drug_011", "drug_026", cl_name), "patchwork")
  # a table without the unit columns
  plts <- heatmaps(heatmap_combo_metrics_panel(drop_unit_columns(dt$excess), dt$isobolograms, "drug_011",
                                               "drug_026", cl_name, as_list = TRUE))
  expect_true(all(list_axis_labels(plts)["y", ] == "drug_011 [\U00B5M]"))
})

test_that("the isobologram heatmaps label the axes with the units of the drugs", {
  dt <- heatmap_unit_tables(by_drug = c(G00001 = "nM", G00026 = "ug/mL"))
  cl_names <- c("cellline_AA", "cellline_EA", "cellline_IB")
  y_lab <- "drug_001 [nM]"
  x_lab <- "drug_026 [\U00B5g/mL]"
  call_plot <- function(dt_excess = dt$excess, ...) {
    heatmap_combo_with_isoref(dt_excess, dt$isobolograms, "drug_001", "drug_026", cl_names[1], ...)
  }

  expect_identical(axis_labels(call_plot()), c(y = y_lab, x = x_lab))
  # the unit follows the drug when the axes are swapped
  expect_identical(axis_labels(call_plot(swap_axes = TRUE)), c(y = x_lab, x = y_lab))
  expect_identical(axis_labels(call_plot(heatmap_unit_tables()$excess)),
                   c(y = "drug_001 [\U00B5M]", x = "drug_026 [\U00B5M]"))
  expect_identical(ggplot2::ggplot_build(call_plot())$data,
                   ggplot2::ggplot_build(call_plot(drop_unit_columns(dt$excess)))$data)

  # the panel with common axes
  call_common <- function(dt_excess = dt$excess, ...) {
    heatmap_combo_with_isoref_panel_common(dt_excess, dt$isobolograms, "drug_001", "drug_026", cl_names, ...)
  }
  expect_identical(axis_labels(call_common()), c(y = y_lab, x = x_lab))
  expect_identical(axis_labels(call_common(swap_axes = TRUE)), c(y = x_lab, x = y_lab))
  expect_identical(axis_labels(call_common(heatmap_unit_tables()$excess)),
                   c(y = "drug_001 [\U00B5M]", x = "drug_026 [\U00B5M]"))

  # the panel of independent plots: the concentrations of two cell lines differ
  dt_excess_2 <- data.table::copy(dt$excess)
  dt_excess_2[CellLineName %in% cl_names[1:2], Concentration := Concentration / 10]
  call_independent <- function(...) {
    heatmap_combo_with_isoref_panel_independent(dt_excess_2, dt$isobolograms, "drug_001", "drug_026", cl_names, ...)
  }
  for (swap in c(FALSE, TRUE)) {
    if (swap) {
      expected <- c(y = x_lab, x = y_lab)
    } else {
      expected <- c(y = y_lab, x = x_lab)
    }
    independent <- call_independent(swap_axes = swap)
    for (i in seq_along(cl_names)) {
      expect_identical(axis_labels(independent[[i]]), expected)
    }
  }

  # the panel function chooses between the two: it needs no unit argument
  expect_identical(axis_labels(heatmap_combo_with_isoref_panel(dt$excess, dt$isobolograms, "drug_001", "drug_026",
                                                               cl_names)),
                   c(y = y_lab, x = x_lab))
  expect_identical(axis_labels(heatmap_combo_with_isoref_panel(dt$excess, dt$isobolograms, "drug_001", "drug_026",
                                                               cl_names, swap_axes = TRUE)),
                   c(y = x_lab, x = y_lab))
  panel_independent <- heatmap_combo_with_isoref_panel(dt_excess_2, dt$isobolograms, "drug_001", "drug_026",
                                                       cl_names, swap_axes = TRUE)
  expect_identical(axis_labels(panel_independent[[1]]), c(y = x_lab, x = y_lab))
})

test_that(".get_combo_axis_labels puts the unit of each drug on its axis", {
  dt <- data.table::data.table(DrugName = "A", DrugName_2 = "B", Concentration_unit = "nM", Concentration_2_unit = "uM")
  expect_identical(.get_combo_axis_labels(dt, "A", "B", FALSE), list(x = "B [\U00B5M]", y = "A [nM]"))
  expect_identical(.get_combo_axis_labels(dt, "A", "B", TRUE), list(x = "A [nM]", y = "B [\U00B5M]"))
  mixed <- data.table::data.table(DrugName = "A", DrugName_2 = "B",
                                  Concentration_unit = c("nM", "uM"), Concentration_2_unit = "uM")
  expect_error(.get_combo_axis_labels(mixed, "A", "B", FALSE), "convert_concentration")
  expect_error(.get_combo_axis_labels(mixed, "A", "B", FALSE), "'A' \\(nM, uM\\)")
  expect_error(.get_combo_axis_labels(mixed, "A", "B", FALSE), class = "gDRplots_mixed_units")
  mixed_2 <- data.table::data.table(DrugName = "A", DrugName_2 = "B",
                                    Concentration_unit = "nM", Concentration_2_unit = c("nM", "uM"))
  expect_error(.get_combo_axis_labels(mixed_2, "A", "B", TRUE), "'B' \\(nM, uM\\)")
  expect_error(.get_combo_axis_labels(mixed_2, "A", "B", TRUE), class = "gDRplots_mixed_units")
  expect_error(.get_combo_axis_labels(dt, 1, "B", FALSE), "drug1_name")
  expect_error(.get_combo_axis_labels(dt, "A", "B", NA), "swap_axes")
  expect_error(.get_combo_axis_labels(list(), "A", "B", FALSE), "dt_excess")
})

test_that("the error of a heatmap axis with two units names the drug", {
  dt <- heatmap_unit_tables(by_drug = c(G00011 = "nM", G00026 = "uM"))
  cl_name <- "cellline_FD"
  # drug 2 has two units on its axis, and drug 1 has two units on its axis
  mixed_2 <- data.table::copy(dt$excess)
  mixed_2[DrugName_2 == "drug_026" & Concentration_2 > 0.5, Concentration_2_unit := "nM"]
  mixed_1 <- data.table::copy(dt$excess)
  mixed_1[DrugName == "drug_011" & Concentration > 0.5, Concentration_unit := "uM"]
  call_plot <- function(dt_excess, ...) {
    heatmap_combo_metrics(dt_excess, dt$isobolograms, "drug_011", "drug_026", cl_name, ...)
  }

  expect_error(call_plot(mixed_2), "'drug_026' \\((nM, uM|uM, nM)\\)")
  expect_error(call_plot(mixed_2, swap_axes = TRUE), "'drug_026' \\((nM, uM|uM, nM)\\)")
  expect_error(call_plot(mixed_1), "'drug_011' \\((nM, uM|uM, nM)\\)")
  expect_error(call_plot(mixed_1, swap_axes = TRUE), "'drug_011' \\((nM, uM|uM, nM)\\)")
  expect_error(heatmap_combo_with_isoref(mixed_1, dt$isobolograms, "drug_011", "drug_026", cl_name), "'drug_011'")
  expect_error(heatmap_combo_metrics_panel(mixed_2, dt$isobolograms, "drug_011", "drug_026", cl_name), "'drug_026'")
  expect_error(heatmap_combo_with_isoref_panel_common(mixed_1, dt$isobolograms, "drug_011", "drug_026", cl_name),
               "'drug_011'")

  # every one of the calls has the class
  cls <- "gDRplots_mixed_units"
  expect_error(call_plot(mixed_2), class = cls)
  expect_error(call_plot(mixed_1, swap_axes = TRUE), class = cls)
  expect_error(heatmap_combo_with_isoref(mixed_1, dt$isobolograms, "drug_011", "drug_026", cl_name), class = cls)
  expect_error(heatmap_combo_metrics_panel(mixed_2, dt$isobolograms, "drug_011", "drug_026", cl_name), class = cls)
  expect_error(heatmap_combo_with_isoref_panel_common(mixed_1, dt$isobolograms, "drug_011", "drug_026", cl_name),
               class = cls)
  expect_error(heatmap_combo_with_isoref_panel(mixed_2, dt$isobolograms, "drug_011", "drug_026", cl_name),
               class = cls)
})
