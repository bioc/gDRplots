context("Test helpers of the metric boxplots")

# geom classes of the layers of a plot, in order
get_layer_geoms <- function(plt) {
  unname(vapply(plt[["layers"]], function(l) class(l$geom)[1], character(1)))
}

test_that(".get_boxplot_settings works as expected", {
  settings <- .get_boxplot_settings()

  expect_type(settings, "list")
  expect_equal(names(settings), c("boxplot_fill", "hline_color", "jitter_points_color", "edge_color"))
  expect_equal(settings$boxplot_fill, .get_setting("BOXPLOT_FILL"))
  expect_equal(settings$hline_color, .get_setting("HLINE_COLOR"))
  expect_equal(settings$jitter_points_color, .get_setting("JITTER_POINST_COLOR"))
  expect_equal(settings$edge_color, .get_setting("EDGE_COLOR"))
})

test_that(".filter_boxplot_data works as expected", {
  dt <- data.table::data.table(normalization_type = c("GR", "GR", "RV", "GR"),
                               fit_source = c("gDR", "alt", "gDR", "gDR"),
                               value = c(1, 2, 3, 4))

  res_1 <- .filter_boxplot_data(dt, "GR", "gDR")
  expect_is(res_1, "data.table")
  expect_equal(res_1[["value"]], c(1, 4))
  expect_equal(.filter_boxplot_data(dt, "GR", "alt")[["value"]], 2)

  # a fit source without rows for the normalization type warns and gives no rows
  expect_warning(res_2 <- .filter_boxplot_data(dt, "RV", "alt"), "No rows with fit_source 'alt'")
  expect_equal(NROW(res_2), 0)

  expect_error(.filter_boxplot_data(as.list(dt), "GR", "gDR"),
               "Assertion on 'dt' failed")
  expect_error(.filter_boxplot_data(dt, c("GR", "RV"), "gDR"),
               "Assertion on 'normalization_type' failed")
  expect_error(.filter_boxplot_data(dt, "GR", 1),
               "Assertion on 'fit_source' failed")
})

test_that(".get_boxplot_fill_color works as expected", {
  expect_equal(.get_boxplot_fill_color(NULL, "#A6CEE3"), "#A6CEE3")
  expect_equal(.get_boxplot_fill_color(c("red", "blue"), "#A6CEE3"), "red")
  expect_equal(.get_boxplot_fill_color(c("red", "notacolor"), "#A6CEE3"), "#A6CEE3")

  expect_error(.get_boxplot_fill_color(seq_len(2), "#A6CEE3"),
               "Assertion on 'colors_vec' failed")
  expect_error(.get_boxplot_fill_color(NULL, c("red", "blue")),
               "Assertion on 'boxplot_fill' failed")
})

test_that(".get_boxplot_category_colors works as expected", {
  dt <- data.table::data.table(category = c("b", "a", "b"))

  # default palette, named by the categories in the order of the rows
  res_1 <- .get_boxplot_category_colors(dt, "category", NULL)
  expect_equal(res_1, stats::setNames(get_qual_colors(2), c("b", "a")))

  # one color per category: taken as given
  expect_equal(.get_boxplot_category_colors(dt, "category", c("red", "blue")),
               c(b = "red", a = "blue"))

  # other number of colors: interpolated
  dt_3 <- data.table::data.table(category = c("x", "y", "z"))
  expect_equal(.get_boxplot_category_colors(dt_3, "category", c("red", "blue")),
               stats::setNames(grDevices::colorRampPalette(c("red", "blue"))(3), c("x", "y", "z")))

  # invalid colors: default palette
  expect_equal(.get_boxplot_category_colors(dt, "category", c("red", "notacolor")),
               stats::setNames(get_qual_colors(2), c("b", "a")))

  expect_error(.get_boxplot_category_colors(dt, "missing_column", NULL),
               "Assertion on 'col_var' failed")
  expect_error(.get_boxplot_category_colors(dt, "category", seq_len(2)),
               "Assertion on 'colors_vec' failed")
})

test_that(".plot_boxplot_plain works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"), value = c(1, 2, 3, NA))
  settings <- .get_boxplot_settings()

  plt_1 <- .plot_boxplot_plain(dt, "group", "value", "red", settings)
  expect_is(plt_1, "gg")
  expect_equal(get_layer_geoms(plt_1),
               c("GeomHline", "GeomBoxplot"))
  expect_equal(plt_1[["layers"]][[1]][["aes_params"]][["colour"]], settings$hline_color)
  expect_equal(plt_1[["layers"]][[2]][["aes_params"]][["fill"]], "red")
  expect_equal(plt_1[["layers"]][[2]][["aes_params"]][["colour"]], settings$edge_color)
  expect_true(plt_1[["layers"]][[2]][["geom_params"]][["na.rm"]])
  expect_equal(NROW(ggplot2::ggplot_build(plt_1)[["data"]][[2]]), 2)

  expect_error(.plot_boxplot_plain(dt, "group", "missing_column", "red", settings),
               "Assertion on 'metric' failed")
  expect_error(.plot_boxplot_plain(dt, c("group", "value"), "value", "red", settings),
               "Assertion on 'group_var' failed")
  expect_error(.plot_boxplot_plain(dt, "group", "value", c("red", "blue"), settings),
               "Assertion on 'fill_color' failed")
  expect_error(.plot_boxplot_plain(dt, "group", "value", "red", list(1)),
               "Assertion on 'settings' failed")
})

test_that(".plot_boxplot_by_category works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"),
                               value = c(1, 2, 3, 4),
                               category = c("x", "x", "y", "y"))
  settings <- .get_boxplot_settings()
  fill_colors <- c(x = "red", y = "blue")

  plt_1 <- .plot_boxplot_by_category(dt, "group", "value", "category", fill_colors, settings)
  expect_is(plt_1, "gg")
  expect_equal(get_layer_geoms(plt_1),
               c("GeomHline", "GeomPoint", "GeomBoxplot"))
  expect_true(plt_1[["layers"]][[2]][["geom_params"]][["na.rm"]])
  expect_equal(unique(ggplot2::ggplot_build(plt_1)[["data"]][[3]][["fill"]]), c("red", "blue"))

  expect_error(.plot_boxplot_by_category(dt, "group", "value", "missing_column", fill_colors, settings),
               "Assertion on 'col_var' failed")
  expect_error(.plot_boxplot_by_category(dt, "group", "value", "category", seq_len(2), settings),
               "Assertion on 'fill_colors' failed")
})

test_that(".plot_boxplot_by_group works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"), value = c(1, 2, 3, 4))
  settings <- .get_boxplot_settings()

  plt_1 <- .plot_boxplot_by_group(dt, "group", "value", c(a = "red", b = "blue"), settings)
  expect_is(plt_1, "gg")
  expect_equal(get_layer_geoms(plt_1),
               c("GeomHline", "GeomBoxplot"))
  expect_equal(ggplot2::ggplot_build(plt_1)[["data"]][[2]][["fill"]], c("red", "blue"))
  expect_false(plt_1[["layers"]][[2]][["show.legend"]])

  expect_error(.plot_boxplot_by_group(dt, "missing_column", "value", c(a = "red"), settings),
               "Assertion on 'group_var' failed")
})

test_that(".add_boxplot_points works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"),
                               value = c(1, 2, 3, 4),
                               point = c("p1", "p2", "p1", "p2"))
  settings <- .get_boxplot_settings()
  plt_1 <- .plot_boxplot_plain(dt, "group", "value", "red", settings)

  # default: points in the color of the settings
  plt_2 <- .add_boxplot_points(plt_1, dt, "point", FALSE, settings)
  expect_length(plt_2[["layers"]], 3)
  expect_equal(class(plt_2[["layers"]][[3]][["geom"]])[1], "GeomPoint")
  expect_equal(plt_2[["layers"]][[3]][["aes_params"]][["colour"]], settings$jitter_points_color)

  # colored points: one color per value of point_var
  plt_3 <- .add_boxplot_points(plt_1, dt, "point", TRUE, settings)
  expect_equal(unique(ggplot2::ggplot_build(plt_3)[["data"]][[3]][["colour"]]), get_qual_colors(2))

  # 10 or more values of point_var: points in the color of the settings
  dt_10 <- data.table::data.table(group = rep(c("a", "b"), 5), value = seq_len(10), point = paste0("p", seq_len(10)))
  plt_4 <- .plot_boxplot_plain(dt_10, "group", "value", "red", settings)
  plt_5 <- .add_boxplot_points(plt_4, dt_10, "point", TRUE, settings)
  expect_equal(plt_5[["layers"]][[3]][["aes_params"]][["colour"]], settings$jitter_points_color)

  expect_error(.add_boxplot_points("not a plot", dt, "point", FALSE, settings),
               "Assertion on 'plt' failed")
  expect_error(.add_boxplot_points(plt_1, dt, "missing_column", FALSE, settings),
               "Assertion on 'point_var' failed")
  expect_error(.add_boxplot_points(plt_1, dt, "point", "yes", settings),
               "Assertion on 'colored_pts_flag' failed")
})

test_that(".resolve_boxplot_groups works as expected", {
  dt <- data.table::data.table(group = c("b", "a", "b", "c", "a"), value = c(1, 2, 3, 4, 5))

  # all groups, sorted
  res_1 <- .resolve_boxplot_groups(dt, "group", NULL)
  expect_equal(res_1$group_names, c("a", "b", "c"))
  expect_null(res_1$group_names_requested)
  expect_equal(NROW(res_1$dt), NROW(dt))

  # requested groups that are in the rows, sorted; the request is kept as given
  res_2 <- .resolve_boxplot_groups(dt, "group", c("b", "a", "b", "x"))
  expect_equal(res_2$group_names, c("a", "b"))
  expect_equal(res_2$group_names_requested, c("b", "a", "x"))
  expect_equal(sort(unique(res_2$dt[["group"]])), c("a", "b"))

  # one group
  expect_warning(.resolve_boxplot_groups(dt, "group", "a"),
                 "The `group_var` sholud have more unique values than 1 to create boxplots.")
  # every group with one row
  expect_warning(.resolve_boxplot_groups(dt[c(1, 2, 4)], "group", NULL),
                 "Every group has only one value.")

  expect_error(.resolve_boxplot_groups(dt, "missing_column", NULL),
               "Assertion on 'group_var' failed")
  expect_error(.resolve_boxplot_groups(dt, "group", seq_len(2)),
               "Assertion on 'group_names' failed")
})

test_that(".get_boxplot_caption works as expected", {
  expect_equal(.get_boxplot_caption(c(NA_real_, NA_real_)), "All values for selected metric are NAs.")
  expect_equal(.get_boxplot_caption(c(Inf, -Inf)), "All values for selected metric are infinite.")
  expect_null(.get_boxplot_caption(c(1, NA, Inf)))

  expect_error(.get_boxplot_caption(c("a", "b")), "Assertion on 'values' failed")
})

test_that(".set_boxplot_rank_labels works as expected", {
  get_dt <- function() {
    data.table::data.table(value = c(3, 1, 2, NA),
                           point = c("p3", "p1", "p2", "p_na"))
  }

  res_1 <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 2, named_n_mode = "top")
  expect_equal(res_1$named_n, 2)
  expect_setequal(res_1$dt[is_labeled == TRUE][["label"]], c("p3", "p2"))
  expect_true(all(res_1$dt[is_labeled == FALSE][["label"]] == ""))

  res_2 <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 2, named_n_mode = "bottom")
  expect_setequal(res_2$dt[is_labeled == TRUE][["label"]], c("p1", "p2"))

  # named_n capped at the number of rows with a value
  res_3 <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 10, named_n_mode = "top")
  expect_equal(res_3$named_n, 3)
  expect_equal(sum(res_3$dt[["is_labeled"]]), 3)

  # no labels for named_n = 0
  res_4 <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 0, named_n_mode = "top")
  expect_equal(res_4$named_n, 0)
  expect_false(any(res_4$dt[["is_labeled"]]))

  # the input table is not changed
  dt <- get_dt()
  res_5 <- .set_boxplot_rank_labels(dt, "value", "point", named_n = 2, named_n_mode = "top")
  expect_equal(dt, get_dt())

  expect_error(.set_boxplot_rank_labels(get_dt(), "missing_column", "point", 2, "top"),
               "Assertion on 'metric' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), c("value", "point"), "point", 2, "top"),
               "Assertion on 'metric' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), "value", c("point", "value"), 2, "top"),
               "Assertion on 'point_var' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), "value", "point", -1, "top"),
               "Assertion on 'named_n' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), "value", "point", 2, "middle"),
               "Assertion on 'named_n_mode' failed")
})

test_that(".add_boxplot_rank_layers works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"),
                               value = c(1, 2, 3, 4),
                               is_labeled = c(TRUE, FALSE, TRUE, FALSE),
                               label = c("p1", "", "p3", ""))
  settings <- .get_boxplot_settings()
  plt_1 <- .plot_boxplot_plain(dt, "group", "value", "red", settings)

  plt_2 <- .add_boxplot_rank_layers(plt_1, dt, "group", "value", named_n = 2, settings)
  expect_equal(get_layer_geoms(plt_2),
               c("GeomHline", "GeomBoxplot", "GeomTextRepel", "GeomPoint"))
  built <- ggplot2::ggplot_build(plt_2)
  expect_equal(built[["data"]][[4]][["colour"]][dt[["is_labeled"]]], c("red", "red"))
  expect_equal(unique(built[["data"]][[4]][["colour"]][!dt[["is_labeled"]]]), settings$jitter_points_color)

  # no labels for named_n = 0
  plt_3 <- .add_boxplot_rank_layers(plt_1, dt, "group", "value", named_n = 0, settings)
  expect_equal(get_layer_geoms(plt_3),
               c("GeomHline", "GeomBoxplot", "GeomPoint"))

  expect_error(.add_boxplot_rank_layers("not a plot", dt, "group", "value", 2, settings),
               "Assertion on 'plt' failed")
  expect_error(.add_boxplot_rank_layers(plt_1, dt, "group", "missing_column", 2, settings),
               "Assertion on 'metric' failed")
  expect_error(.add_boxplot_rank_layers(plt_1, dt, "group", "value", -1, settings),
               "Assertion on 'named_n' failed")
})

test_that(".add_boxplot_theme works as expected", {
  plt_1 <- .add_boxplot_theme(ggplot2::ggplot())

  expect_is(plt_1, "gg")
  expect_equal(plt_1[["theme"]][["axis.text.x"]][["angle"]], 90)
  expect_equal(plt_1[["theme"]][["axis.text.x"]][["size"]], 8)
  expect_equal(plt_1[["theme"]][["axis.text.y"]][["size"]], 8)
  expect_equal(plt_1[["theme"]][["plot.title"]][["size"]], 10)
  expect_is(plt_1[["theme"]][["panel.grid.minor"]], "element_blank")

  expect_error(.add_boxplot_theme("not a plot"), "Assertion on 'plt' failed")
})

test_that(".plot_boxplot_metric_by_grp works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b", "c"),
                               point = c("p1", "p2", "p3", "p4", "p5"),
                               xc50 = c(0.01, 0.1, 1, Inf, 10),
                               score = c(0.1, 0.2, 0.3, 0.4, NA))

  # xc50 in log10, infinite values kept by default
  plt_1 <- .plot_boxplot_metric_by_grp(dt, "group", NULL, "xc50", "point",
                                     named_n = 2, named_n_mode = "bottom", grouped_flag = FALSE,
                                     colors_vec = NULL, normalization_type = "GR",
                                     selection_label = "drug_001")
  expect_is(plt_1, "gg")
  expect_equal(get_layer_geoms(plt_1), c("GeomHline", "GeomBoxplot", "GeomTextRepel", "GeomPoint"))
  expect_equal(plt_1[["labels"]][["title"]], sprintf("%s for drug_001 by group", get_hm_title("xc50", "GR")))
  expect_equal(plt_1[["labels"]][["y"]], get_hm_title("xc50", "GR"))
  expect_null(plt_1[["labels"]][["caption"]])
  expect_true(Inf %in% plt_1[["data"]][["xc50"]])
  expect_equal(sort(plt_1[["data"]][is.finite(xc50)][["xc50"]]), log10(c(0.01, 0.1, 1, 10)))
  expect_setequal(plt_1[["data"]][is_labeled == TRUE][["label"]], c("p1", "p2"))

  # with_inf = FALSE: infinite values are NA
  plt_2 <- .plot_boxplot_metric_by_grp(dt, "group", NULL, "xc50", "point",
                                     named_n = 2, named_n_mode = "top", grouped_flag = FALSE,
                                     colors_vec = NULL, normalization_type = "GR",
                                     selection_label = "drug_001", with_inf = FALSE)
  expect_false(any(is.infinite(plt_2[["data"]][["xc50"]])))
  expect_setequal(plt_2[["data"]][is_labeled == TRUE][["label"]], c("p5", "p3"))

  # other metric: no log10; requested groups and colors by group
  plt_3 <- .plot_boxplot_metric_by_grp(dt, "group", c("a", "b"), "score", "point",
                                     named_n = 0, named_n_mode = "top", grouped_flag = TRUE,
                                     colors_vec = c("red", "blue"), normalization_type = "GR",
                                     selection_label = "cellline_AA")
  expect_equal(get_layer_geoms(plt_3), c("GeomHline", "GeomBoxplot", "GeomPoint"))
  expect_equal(sort(plt_3[["data"]][["score"]]), c(0.1, 0.2, 0.3, 0.4))
  expect_equal(levels(plt_3[["data"]][["group"]]), c("a", "b"))
  expect_equal(ggplot2::ggplot_build(plt_3)[["data"]][[2]][["fill"]], c("red", "blue"))

  # all values NA: caption
  dt_na <- data.table::copy(dt)[, score := NA_real_]
  plt_4 <- .plot_boxplot_metric_by_grp(dt_na, "group", NULL, "score", "point",
                                     named_n = 2, named_n_mode = "top", grouped_flag = FALSE,
                                     colors_vec = NULL, normalization_type = "GR",
                                     selection_label = "cellline_AA")
  expect_equal(plt_4[["labels"]][["caption"]], "All values for selected metric are NAs.")

  expect_error(.plot_boxplot_metric_by_grp(dt, "group", NULL, "missing_column", "point", 2, "top", FALSE,
                                           NULL, "GR", "drug_001"),
               "Assertion on 'metric' failed")
  expect_error(.plot_boxplot_metric_by_grp(dt, "group", NULL, "xc50", "point", 2, "top", FALSE,
                                           NULL, "GR", c("a", "b")),
               "Assertion on 'selection_label' failed")
  expect_error(.plot_boxplot_metric_by_grp(dt, "group", NULL, "xc50", "point", 2, "top", FALSE,
                                           NULL, "GR", "drug_001", with_inf = "yes"),
               "Assertion on 'with_inf' failed")
})
