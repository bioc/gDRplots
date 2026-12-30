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

  res <- .filter_boxplot_data(dt, "GR", "gDR")
  expect_is(res, "data.table")
  expect_equal(res[["value"]], c(1, 4))
  expect_equal(.filter_boxplot_data(dt, "GR", "alt")[["value"]], 2)

  # a fit source without rows for the normalization type warns and gives no rows
  expect_warning(res <- .filter_boxplot_data(dt, "RV", "alt"), "No rows with fit_source 'alt'")
  expect_equal(NROW(res), 0)

  expect_error(.filter_boxplot_data(as.data.frame(dt), "GR", "gDR"),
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
  res <- .get_boxplot_category_colors(dt, "category", NULL)
  expect_equal(res, stats::setNames(get_qual_colors(2), c("b", "a")))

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

  plt <- .plot_boxplot_plain(dt, "group", "value", "red", settings, na_rm = TRUE)
  expect_is(plt, "gg")
  expect_equal(get_layer_geoms(plt),
               c("GeomHline", "GeomBoxplot"))
  expect_equal(plt[["layers"]][[1]][["aes_params"]][["colour"]], settings$hline_color)
  expect_equal(plt[["layers"]][[2]][["aes_params"]][["fill"]], "red")
  expect_equal(plt[["layers"]][[2]][["aes_params"]][["colour"]], settings$edge_color)
  expect_true(plt[["layers"]][[2]][["geom_params"]][["na.rm"]])
  expect_false(.plot_boxplot_plain(dt, "group", "value", "red", settings,
                                   na_rm = FALSE)[["layers"]][[2]][["geom_params"]][["na.rm"]])
  expect_equal(NROW(ggplot2::ggplot_build(plt)[["data"]][[2]]), 2)

  expect_error(.plot_boxplot_plain(dt, "group", "missing_column", "red", settings, na_rm = TRUE),
               "Assertion on 'metric' failed")
  expect_error(.plot_boxplot_plain(dt, c("group", "value"), "value", "red", settings, na_rm = TRUE),
               "Assertion on 'group_var' failed")
  expect_error(.plot_boxplot_plain(dt, "group", "value", c("red", "blue"), settings, na_rm = TRUE),
               "Assertion on 'fill_color' failed")
  expect_error(.plot_boxplot_plain(dt, "group", "value", "red", list(1), na_rm = TRUE),
               "Assertion on 'settings' failed")
  expect_error(.plot_boxplot_plain(dt, "group", "value", "red", settings, na_rm = "yes"),
               "Assertion on 'na_rm' failed")
})

test_that(".plot_boxplot_by_category works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"),
                               value = c(1, 2, 3, 4),
                               category = c("x", "x", "y", "y"))
  settings <- .get_boxplot_settings()
  fill_colors <- c(x = "red", y = "blue")

  plt <- .plot_boxplot_by_category(dt, "group", "value", "category", fill_colors, settings,
                                   na_rm_points = TRUE)
  expect_is(plt, "gg")
  expect_equal(get_layer_geoms(plt),
               c("GeomHline", "GeomPoint", "GeomBoxplot"))
  expect_true(plt[["layers"]][[2]][["geom_params"]][["na.rm"]])
  expect_equal(unique(ggplot2::ggplot_build(plt)[["data"]][[3]][["fill"]]), c("red", "blue"))
  expect_false(.plot_boxplot_by_category(dt, "group", "value", "category", fill_colors, settings,
                                         na_rm_points = FALSE)[["layers"]][[2]][["geom_params"]][["na.rm"]])

  expect_error(.plot_boxplot_by_category(dt, "group", "value", "missing_column", fill_colors, settings,
                                         na_rm_points = TRUE),
               "Assertion on 'col_var' failed")
  expect_error(.plot_boxplot_by_category(dt, "group", "value", "category", seq_len(2), settings,
                                         na_rm_points = TRUE),
               "Assertion on 'fill_colors' failed")
})

test_that(".plot_boxplot_by_group works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"), value = c(1, 2, 3, 4))
  settings <- .get_boxplot_settings()

  plt <- .plot_boxplot_by_group(dt, "group", "value", c(a = "red", b = "blue"), settings)
  expect_is(plt, "gg")
  expect_equal(get_layer_geoms(plt),
               c("GeomHline", "GeomBoxplot"))
  expect_equal(ggplot2::ggplot_build(plt)[["data"]][[2]][["fill"]], c("red", "blue"))
  expect_false(plt[["layers"]][[2]][["show.legend"]])

  expect_error(.plot_boxplot_by_group(dt, "missing_column", "value", c(a = "red"), settings),
               "Assertion on 'group_var' failed")
})

test_that(".add_boxplot_points works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"),
                               value = c(1, 2, 3, 4),
                               point = c("p1", "p2", "p1", "p2"))
  settings <- .get_boxplot_settings()
  plt <- .plot_boxplot_plain(dt, "group", "value", "red", settings, na_rm = TRUE)

  # default: points in the color of the settings
  res <- .add_boxplot_points(plt, dt, "point", FALSE, settings)
  expect_length(res[["layers"]], 3)
  expect_equal(class(res[["layers"]][[3]][["geom"]])[1], "GeomPoint")
  expect_equal(res[["layers"]][[3]][["aes_params"]][["colour"]], settings$jitter_points_color)

  # colored points: one color per value of point_var
  res <- .add_boxplot_points(plt, dt, "point", TRUE, settings)
  expect_equal(unique(ggplot2::ggplot_build(res)[["data"]][[3]][["colour"]]), get_qual_colors(2))

  # 10 or more values of point_var: points in the color of the settings
  dt_10 <- data.table::data.table(group = rep(c("a", "b"), 5), value = seq_len(10), point = paste0("p", seq_len(10)))
  plt_10 <- .plot_boxplot_plain(dt_10, "group", "value", "red", settings, na_rm = TRUE)
  res <- .add_boxplot_points(plt_10, dt_10, "point", TRUE, settings)
  expect_equal(res[["layers"]][[3]][["aes_params"]][["colour"]], settings$jitter_points_color)

  expect_error(.add_boxplot_points("not a plot", dt, "point", FALSE, settings),
               "Assertion on 'plt' failed")
  expect_error(.add_boxplot_points(plt, dt, "missing_column", FALSE, settings),
               "Assertion on 'point_var' failed")
  expect_error(.add_boxplot_points(plt, dt, "point", "yes", settings),
               "Assertion on 'colored_pts_flag' failed")
})

test_that(".resolve_boxplot_groups works as expected", {
  dt <- data.table::data.table(group = c("b", "a", "b", "c", "a"), value = c(1, 2, 3, 4, 5))

  # all groups, sorted
  res <- .resolve_boxplot_groups(dt, "group", NULL)
  expect_equal(res$group_names, c("a", "b", "c"))
  expect_null(res$group_names_requested)
  expect_equal(NROW(res$dt), NROW(dt))

  # requested groups that are in the rows, sorted; the request is kept as given
  res <- .resolve_boxplot_groups(dt, "group", c("b", "a", "b", "x"))
  expect_equal(res$group_names, c("a", "b"))
  expect_equal(res$group_names_requested, c("b", "a", "x"))
  expect_equal(sort(unique(res$dt[["group"]])), c("a", "b"))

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

test_that(".set_boxplot_rank_labels works as expected", {
  get_dt <- function() {
    data.table::data.table(value = c(3, 1, 2, NA), point = c("p3", "p1", "p2", "p_na"))
  }

  res <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 2, named_n_mode = "top", named_n_max = 3)
  expect_equal(res$named_n, 2)
  expect_setequal(res$dt[is_labeled == TRUE][["label"]], c("p3", "p2"))
  expect_true(all(res$dt[is_labeled == FALSE][["label"]] == ""))

  res <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 2, named_n_mode = "bottom", named_n_max = 3)
  expect_setequal(res$dt[is_labeled == TRUE][["label"]], c("p1", "p2"))

  # named_n capped at named_n_max
  res <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 10, named_n_mode = "top", named_n_max = 3)
  expect_equal(res$named_n, 3)
  expect_equal(sum(res$dt[["is_labeled"]]), 3)

  # no labels for named_n = 0
  res <- .set_boxplot_rank_labels(get_dt(), "value", "point", named_n = 0, named_n_mode = "top", named_n_max = 3)
  expect_equal(res$named_n, 0)
  expect_false(any(res$dt[["is_labeled"]]))

  # the input table is not changed
  dt <- get_dt()
  res <- .set_boxplot_rank_labels(dt, "value", "point", named_n = 2, named_n_mode = "top", named_n_max = 3)
  expect_equal(dt, get_dt())

  expect_error(.set_boxplot_rank_labels(get_dt(), "missing_column", "point", 2, "top", 3),
               "Assertion on 'metric' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), c("value", "point"), "point", 2, "top", 3),
               "Assertion on 'metric' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), "value", c("point", "value"), 2, "top", 3),
               "Assertion on 'point_var' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), "value", "point", -1, "top", 3),
               "Assertion on 'named_n' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), "value", "point", 2, "middle", 3),
               "Assertion on 'named_n_mode' failed")
  expect_error(.set_boxplot_rank_labels(get_dt(), "value", "point", 2, "top", -1),
               "Assertion on 'named_n_max' failed")
})

test_that(".add_boxplot_rank_layers works as expected", {
  dt <- data.table::data.table(group = c("a", "a", "b", "b"),
                               value = c(1, 2, 3, 4),
                               is_labeled = c(TRUE, FALSE, TRUE, FALSE),
                               label = c("p1", "", "p3", ""))
  settings <- .get_boxplot_settings()
  plt <- .plot_boxplot_plain(dt, "group", "value", "red", settings, na_rm = TRUE)

  res <- .add_boxplot_rank_layers(plt, dt, "group", "value", named_n = 2, settings)
  expect_equal(get_layer_geoms(res),
               c("GeomHline", "GeomBoxplot", "GeomTextRepel", "GeomPoint"))
  built <- ggplot2::ggplot_build(res)
  expect_equal(built[["data"]][[4]][["colour"]][dt[["is_labeled"]]], c("red", "red"))
  expect_equal(unique(built[["data"]][[4]][["colour"]][!dt[["is_labeled"]]]), settings$jitter_points_color)

  # no labels for named_n = 0
  res <- .add_boxplot_rank_layers(plt, dt, "group", "value", named_n = 0, settings)
  expect_equal(get_layer_geoms(res),
               c("GeomHline", "GeomBoxplot", "GeomPoint"))

  expect_error(.add_boxplot_rank_layers("not a plot", dt, "group", "value", 2, settings),
               "Assertion on 'plt' failed")
  expect_error(.add_boxplot_rank_layers(plt, dt, "group", "missing_column", 2, settings),
               "Assertion on 'metric' failed")
  expect_error(.add_boxplot_rank_layers(plt, dt, "group", "value", -1, settings),
               "Assertion on 'named_n' failed")
})

test_that(".add_boxplot_theme works as expected", {
  plt <- .add_boxplot_theme(ggplot2::ggplot())

  expect_is(plt, "gg")
  expect_equal(plt[["theme"]][["axis.text.x"]][["angle"]], 90)
  expect_equal(plt[["theme"]][["axis.text.x"]][["size"]], 8)
  expect_equal(plt[["theme"]][["axis.text.y"]][["size"]], 8)
  expect_equal(plt[["theme"]][["plot.title"]][["size"]], 10)
  expect_is(plt[["theme"]][["panel.grid.minor"]], "element_blank")

  expect_error(.add_boxplot_theme("not a plot"), "Assertion on 'plt' failed")
})
