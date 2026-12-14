context("Test fitting_qc")

test_that("plot_var_stat_qc works as expected", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]

  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  cl_name <- dt_metrics[["CellLineName"]][1]

  plt_1 <- plot_var_stat_qc(dt_assay = dt_metrics,
                            cl_name = cl_name)
  expect_is(plt_1, "gg")
  expect_length(plt_1[["layers"]], 4)
  expect_true(grepl(cl_name, plt_1[["labels"]][["title"]]))
  expect_true(grepl("r2", plt_1[["labels"]][["y"]]))
  expect_true(grepl("GR", plt_1[["labels"]][["y"]]))
  expect_equal(NROW(ggplot2::ggplot_build(plt_1)[["data"]][[3]]),
               NROW(unique(dt_metrics[["DrugName"]])))

  plt_2 <- plot_var_stat_qc(dt_assay = dt_metrics,
                            cl_name = cl_name,
                            normalization_type = "RV")
  expect_is(plt_2, "gg")
  expect_true(grepl("RV", plt_2[["labels"]][["y"]]))

  plt_3 <- plot_var_stat_qc(dt_assay = dt_metrics,
                            cl_name = cl_name,
                            metric = "x_AOC",
                            normalization_type = "RV",
                            with_table = TRUE)
  expect_s3_class(plt_3, "patchwork")

  # scenario: CellLineName column is a factor
  dt_metrics_factor <- data.table::copy(dt_metrics)
  dt_metrics_factor[["CellLineName"]] <- factor(dt_metrics_factor[["CellLineName"]])
  plt_4 <- plot_var_stat_qc(dt_assay = dt_metrics_factor,
                            cl_name = cl_name)
  expect_is(plt_4, "gg")
  expect_true(grepl(cl_name, plt_4[["labels"]][["title"]]))

  expect_error(plot_var_stat_qc(dt_assay = unlist(dt_metrics),
                                cl_name = cl_name),
               "Assertion on 'dt_assay' failed: Must be a data.table")
  expect_error(plot_var_stat_qc(dt_assay = dt_metrics,
                                cl_name = c("cl_1", "cl_2")),
               "Assertion on 'cl_name' failed: Must have length 1.")
  expect_error(plot_var_stat_qc(dt_assay = dt_metrics,
                                cl_name = "unknown_cl"),
               "Assertion on 'cl_name' failed: Must be element of set")
  expect_error(plot_var_stat_qc(dt_assay = dt_metrics,
                                cl_name = cl_name,
                                metric = "strange_metric"),
               "Assertion on 'metric' failed: Must be element of set")
  expect_error(plot_var_stat_qc(dt_assay = dt_metrics,
                                cl_name = cl_name,
                                normalization_type = "XX"),
               "Assertion on 'normalization_type' failed: Must be element of set")
  expect_error(plot_var_stat_qc(dt_assay = dt_metrics,
                                cl_name = cl_name,
                                with_table = "yes"),
               "Assertion on 'with_table' failed: Must be of type 'logical flag'")
})

test_that("plot_fitting_acc works as expected", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]

  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  cl_name <- dt_metrics[["CellLineName"]][1]

  plt_1 <- plot_fitting_acc(dt_assay = dt_metrics,
                            cl_name = cl_name)
  expect_is(plt_1, "gg")

  plt_2 <- plot_fitting_acc(dt_assay = dt_metrics,
                            cl_name = cl_name,
                            normalization_type = "RV")
  expect_is(plt_2, "gg")

  dt_metric_NA <- data.table::copy(dt_metrics)
  dt_metric_NA[CellLineName == cl_name]$r2 <- NA

  expect_warning({
    plt_3 <- plot_fitting_acc(dt_assay = dt_metric_NA,
                              cl_name = cl_name)
    } , sprintf("Missing data for %s in GR normalization type.", cl_name))
  expect_length(ggplot2::ggplot_build(plt_3)[["data"]][[1]], 0)

  # scenario: CellLineName column is a factor
  dt_metrics_factor <- data.table::copy(dt_metrics)
  dt_metrics_factor[["CellLineName"]] <- factor(dt_metrics_factor[["CellLineName"]])
  plt_4 <- plot_fitting_acc(dt_assay = dt_metrics_factor,
                            cl_name = cl_name)
  expect_is(plt_4, "gg")

  expect_error(plot_fitting_acc(dt_assay = unlist(dt_metrics),
                                cl_name = cl_name),
               "Assertion on 'dt_assay' failed: Must be a data.table")
  expect_error(plot_fitting_acc(dt_assay = dt_metrics,
                                cl_name = 123),
               "Assertion on 'cl_name' failed: Must be of type 'string'")
  expect_error(plot_fitting_acc(dt_assay = dt_metrics,
                                cl_name = "unknown_cl"),
               "Assertion on 'cl_name' failed: Must be element of set")
  expect_error(plot_fitting_acc(dt_assay = dt_metrics,
                                cl_name = cl_name,
                                normalization_type = "XX"),
               "Assertion on 'normalization_type' failed: Must be element of set")
})

test_that("heatmap_control_mapping_qc works as expected", {
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  cdata <- SummarizedExperiment::colData(se)
  rdata <- SummarizedExperiment::rowData(se)

  treat <- gDRutils::convert_se_assay_to_dt(se, "RawTreated")
  controls <- gDRutils::convert_se_assay_to_dt(se, "Controls")

  plt_1 <- heatmap_control_mapping_qc(dt_treat = treat,
                                      dt_controls = controls)
  expect_is(plt_1, "pheatmap")
  expect_equal(plt_1$gtable$grobs[[1]]$label, "Counts of mapped controls") # title
  expect_equal(plt_1$gtable$grobs[[3]]$label, cdata[["CellLineName"]])
  expect_equal(plt_1$gtable$grobs[[4]]$label, rdata[["DrugName"]])
  expect_true(all(vapply(plt_1$gtable$grobs[[2]]$children[[1]]$gp$fill, is_valid_color, logical(1))))
  expect_length(unique(as.vector(plt_1$gtable$grobs[[2]]$children[[1]]$gp$fill)), 1)

  # lack of controls
  controls_2 <- controls[DrugName %in% c("drug_002", "drug_011")]
  plt_2 <- heatmap_control_mapping_qc(dt_treat = treat,
                                      dt_controls = controls_2)
  expect_length(unique(as.vector(plt_2$gtable$grobs[[2]]$children[[1]]$gp$fill)), 2)

  # random lack of controls
  controls_3 <- controls[CorrectedReadout %in% 98:99]
  frequency <- controls_3[, .N, by = .(rId, cId)]
  plt_3 <- heatmap_control_mapping_qc(dt_treat = treat,
                                      dt_controls = controls_3)
  expect_length(unique(as.vector(plt_3$gtable$grobs[[2]]$children[[1]]$gp$fill)),
                NROW(unique(frequency$N)) + 1) # number of unique val + "red" for NA

  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  cdata <- SummarizedExperiment::colData(se)
  rdata <- SummarizedExperiment::rowData(se)

  treat <- gDRutils::convert_se_assay_to_dt(se, "RawTreated")
  controls <- gDRutils::convert_se_assay_to_dt(se, "Controls")

  plt_4 <- heatmap_control_mapping_qc(dt_treat = treat,
                                      dt_controls = controls)
  expect_is(plt_4, "pheatmap")
  expect_equal(plt_4$gtable$grobs[[1]]$label, "Counts of mapped controls") # title
  expect_equal(plt_4$gtable$grobs[[3]]$label, cdata[["CellLineName"]])
  expect_equal(plt_4$gtable$grobs[[4]]$label,
               paste(rdata[["DrugName"]], rdata[["DrugName_2"]], sep = " x "))
  expect_true(all(vapply(plt_4$gtable$grobs[[2]]$children[[1]]$gp$fill, is_valid_color, logical(1))))
  expect_length(NROW(unique(plt_4$gtable$grobs[[2]]$children[[1]]$gp$fill)), 1)

  # labels are matched by id, not by the row order of dt_treat
  treat_rev <- treat[rev(seq_len(NROW(treat)))]
  plt_5 <- heatmap_control_mapping_qc(dt_treat = treat_rev,
                                      dt_controls = controls)
  r_ids <- sort(unique(treat$rId))
  c_ids <- sort(unique(treat$cId))
  expect_equal(plt_5$gtable$grobs[[4]]$label,
               paste(rdata[r_ids, "DrugName"], rdata[r_ids, "DrugName_2"], sep = " x "))
  expect_equal(plt_5$gtable$grobs[[3]]$label, cdata[c_ids, "CellLineName"])

  # metadata unified with record ids give many labels per id: one label per row
  treat_u <- gDRutils::convert_se_assay_to_dt(se, "RawTreated", unify_metadata = TRUE,
                                             merge_additional_variables = TRUE)
  plt_6 <- heatmap_control_mapping_qc(dt_treat = treat_u,
                                      dt_controls = controls)
  lbl <- plt_6$gtable$grobs[[4]]$label
  expect_length(lbl, length(r_ids))
  expect_true(all(startsWith(lbl, rdata[r_ids, "DrugName"])))


  expect_error(heatmap_control_mapping_qc(dt_treat = unlist(treat),
                                          dt_controls = controls),
               "Assertion on 'dt_treat' failed: Must be a data.table")
  expect_error(heatmap_control_mapping_qc(dt_treat = treat,
                                          dt_controls = as.list(controls)),
               "Assertion on 'dt_controls' failed: Must be a data.table")
})

test_that(".table_to_ggplot works as expected", {
  dt <- data.table::data.table(drug = c("DrugA", "DrugB"), r2 = c(0.95, 0.82))
  plt <- gDRplots:::.table_to_ggplot(dt)
  expect_is(plt, "gg")
  build <- ggplot2::ggplot_build(plt)
  expect_true("label" %in% names(build$data[[2]]))
  expect_equal(NROW(build$data[[2]]), 6L) # 2 columns * (1 header + 2 rows)

  expect_error(gDRplots:::.table_to_ggplot("not a dt"),
               "Assertion on 'dt' failed")
})

test_that("plot_var_stat_qc and plot_fitting_acc plot the rows of one fit source", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_gdr <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  dt_metrics <- add_second_fit_source(dt_gdr)
  cl_name <- dt_gdr[["CellLineName"]][1]
  n_drugs <- NROW(unique(dt_gdr[CellLineName == cl_name & normalization_type == "RV", DrugName]))

  # default fit_source
  stat_gdr <- plot_var_stat_qc(dt_metrics, cl_name, normalization_type = "RV")
  expect_equal(NROW(stat_gdr$data), n_drugs)
  expect_identical(unique(stat_gdr$data$fit_source), "gDR")
  expect_equal(get_layer_data(stat_gdr),
               get_layer_data(plot_var_stat_qc(dt_gdr, cl_name, normalization_type = "RV")))
  # the data of the plot of plot_fitting_acc() holds the cells of its table, one row per drug and column
  acc_gdr <- plot_fitting_acc(dt_metrics, cl_name, normalization_type = "RV")
  expect_equal(NROW(acc_gdr$data), (n_drugs + 1) * 3)
  expect_equal(acc_gdr$data, plot_fitting_acc(dt_gdr, cl_name, normalization_type = "RV")$data)

  # the other source has its own statistics
  stat_alt <- plot_var_stat_qc(dt_metrics, cl_name, normalization_type = "RV", fit_source = "alt")
  expect_equal(NROW(stat_alt$data), n_drugs)
  expect_identical(unique(stat_alt$data$fit_source), "alt")
  expect_equal(stat_alt$data$r2, stat_gdr$data$r2 * SECOND_SOURCE_FACTORS[["r2"]])
  dt_alt <- data.table::copy(dt_metrics[fit_source == "alt"])[, fit_source := "gDR"]
  acc_alt <- plot_fitting_acc(dt_metrics, cl_name, normalization_type = "RV", fit_source = "alt")
  expect_equal(acc_alt$data, plot_fitting_acc(dt_alt, cl_name, normalization_type = "RV")$data)
  expect_false(isTRUE(all.equal(acc_alt$data, acc_gdr$data)))

  # a fit source of the table gives no warning
  expect_warning(plt <- plot_var_stat_qc(dt_metrics, cl_name, normalization_type = "RV", fit_source = "alt"), NA)
  expect_s3_class(plt, "ggplot")
  expect_warning(plt <- plot_fitting_acc(dt_metrics, cl_name, normalization_type = "RV", fit_source = "alt"), NA)
  expect_s3_class(plt, "patchwork")

  expect_error(plot_var_stat_qc(dt_metrics, cl_name, fit_source = 1),
               "Assertion on 'fit_source' failed: Must be of type 'string'")
  expect_error(plot_fitting_acc(dt_metrics, cl_name, fit_source = NULL),
               "Assertion on 'fit_source' failed: Must be of type 'string'")
})

test_that("plot_var_stat_qc and plot_fitting_acc warn once about a fit source without rows", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- add_second_fit_source(gDRutils::convert_se_assay_to_dt(se, "Metrics"))
  cl_name <- dt_metrics[["CellLineName"]][1]
  msg <- "fit_source 'no_such_source' for normalization type 'RV'; the fit sources of the data are: 'gDR', 'alt'"

  # plot_var_stat_qc returns a plot without data
  warns <- testthat::capture_warnings(
    plt <- plot_var_stat_qc(dt_metrics, cl_name, normalization_type = "RV", fit_source = "no_such_source"))
  expect_length(warns, 1L)
  expect_match(warns, msg, fixed = TRUE)
  expect_s3_class(plt, "ggplot")
  expect_equal(NROW(plt$data), 0L)

  # plot_fitting_acc raises the same warning once for both panels and returns an empty plot
  warns <- testthat::capture_warnings(
    plt <- plot_fitting_acc(dt_metrics, cl_name, normalization_type = "RV", fit_source = "no_such_source"))
  expect_length(warns, 1L)
  expect_match(warns, msg, fixed = TRUE)
  expect_s3_class(plt, "ggplot")
  expect_length(ggplot2::ggplot_build(plt)[["data"]][[1]], 0)

  # the check of missing data is made on the rows of the fit source: r2 is missing for one source only
  dt_na <- data.table::copy(dt_metrics)
  dt_na[fit_source == "alt" & CellLineName == cl_name, r2 := NA_real_]
  expect_warning(plt <- plot_fitting_acc(dt_na, cl_name, normalization_type = "RV"), NA)
  expect_s3_class(plt, "patchwork")
  expect_warning(
    plt <- plot_fitting_acc(dt_na, cl_name, normalization_type = "RV", fit_source = "alt"),
    sprintf("Missing data for %s in RV normalization type.", cl_name), fixed = TRUE)
  expect_length(ggplot2::ggplot_build(plt)[["data"]][[1]], 0)
})

test_that("plot_var_stat_qc and plot_fitting_acc use a table without a fit_source column as it is", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_gdr <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  dt_no_source <- data.table::copy(dt_gdr)[, fit_source := NULL]
  cl_name <- dt_gdr[["CellLineName"]][1]

  expect_warning(stat <- plot_var_stat_qc(dt_no_source, cl_name, normalization_type = "RV"), NA)
  expect_equal(get_layer_data(stat), get_layer_data(plot_var_stat_qc(dt_gdr, cl_name, normalization_type = "RV")))
  expect_warning(acc <- plot_fitting_acc(dt_no_source, cl_name, normalization_type = "RV"), NA)
  expect_equal(acc$data, plot_fitting_acc(dt_gdr, cl_name, normalization_type = "RV")$data)
  # whatever source is asked for: there is none to select from
  expect_warning(stat_other <- plot_var_stat_qc(dt_no_source, cl_name, normalization_type = "RV",
                                                fit_source = "other"), NA)
  expect_equal(get_layer_data(stat_other), get_layer_data(stat))
})

test_that("plot_var_stat_qc and plot_fitting_acc of a table with only the default fit source plot its rows", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_gdr <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
  expect_identical(unique(dt_gdr[["fit_source"]]), "gDR")
  cl_name <- dt_gdr[["CellLineName"]][1]
  cl_clid <- unique(dt_gdr[CellLineName == cl_name, clid])
  rows <- dt_gdr[CellLineName == cl_name & normalization_type == "GR"]
  format_cells <- function(x) {
    x <- as.character(if (is.numeric(x)) round(x, 3) else x)
    ifelse(is.na(x), "", x)
  }

  # the call with the default arguments plots every row of the cell line and the normalization type
  stat <- plot_var_stat_qc(dt_gdr, cl_name)
  expect_equal(stat$data, rows)
  expect_identical(stat$labels$title, sprintf("%s (%s)", cl_name, cl_clid))
  expect_identical(stat$labels$y, "r2 for GR")
  expect_length(stat$layers, 4L)
  expect_equal(get_layer_data(stat, geom = "GeomPoint")[[1]][["y"]], rows[["r2"]])
  expect_equal(get_layer_data(stat, geom = "GeomSegment")[[1]][["yend"]], rows[["r2"]])
  expect_equal(plot_var_stat_qc(dt_gdr, cl_name, metric = "rss", normalization_type = "RV")$data,
               dt_gdr[CellLineName == cl_name & normalization_type == "RV"])

  # and the table of the panel holds the r2 and the rss of these rows, in the order of the rss
  acc <- plot_fitting_acc(dt_gdr, cl_name)
  tab <- rows[order(rss), list(DrugName, r2, rss)]
  expect_identical(acc$data$label,
                   c("DrugName", format_cells(tab[["DrugName"]]), "r2", format_cells(tab[["r2"]]),
                     "rss", format_cells(tab[["rss"]])))
})
