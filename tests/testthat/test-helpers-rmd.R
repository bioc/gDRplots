context("Test helpers-rmd")

test_that("prep_plot_chunk works as expected", {
  plotlist <- lapply(unique(iris$Species), function(iris_name) {
    ggplot2::ggplot(iris[iris$Species == iris_name, c("Sepal.Length", "Sepal.Width")]) +
      ggplot2::geom_point(ggplot2::aes(x = Sepal.Length, y = Sepal.Width))
  })
  names(plotlist) <- unique(iris$Species)
  linklist <- lapply(unique(iris$Species), function(iris_name) {
    file.path("plot", paste0(iris_name, ".png"))
  })
  names(linklist) <- unique(iris$Species)
  dwnlist <- lapply(unique(iris$Species), function(iris_name) {
    file.path("tables", paste0(iris_name, ".xlsx"))
  })
  names(dwnlist) <- unique(iris$Species)

  res_1 <- prep_plot_chunk(plt_list = plotlist,
                           chunk_name = "iris")
  expect_is(res_1, "list")
  expect_length(res_1, NROW(plotlist))
  expect_true(all(vapply(seq_along(res_1), function(i) grepl("###", res_1[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(res_1), function(i) {
    grepl(unique(iris$Species)[i], res_1[[i]]) }, logical(1))))

  res_2 <- prep_plot_chunk(plt_list = plotlist,
                           chunk_name = "iris",
                           link_list = linklist,
                           dwn_list = dwnlist,
                           header_level = 2)
  expect_true(all(vapply(seq_along(res_2), function(i) grepl("##", res_2[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(res_2), function(i) grepl("_blank", res_2[[i]]), logical(1)))) # link_list
  expect_true(all(vapply(seq_along(res_2), function(i) grepl("download>", res_2[[i]]), logical(1)))) # dwn_list

  # scenario: incomplete list of links
  res_3 <- prep_plot_chunk(plt_list = plotlist,
                           chunk_name = "iris",
                           link_list = linklist[1:2],
                           dwn_list = dwnlist,
                           header_level = 2)
  expect_false(all(vapply(seq_along(res_3), function(i) grepl("_blank", res_3[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(res_3), function(i) grepl("download>", res_3[[i]]), logical(1))))

  # scenario: plotlist without names
  plotlist_noname <- plotlist
  names(plotlist_noname) <- NULL

  res_4 <- prep_plot_chunk(plt_list = plotlist_noname,
                           chunk_name = "CHUNK")
  expect_is(res_4, "list")
  expect_length(res_4, NROW(plotlist))
  expect_true(all(vapply(seq_along(res_4), function(i) {
    grepl(sprintf("### %s", i), res_4[[i]]) }, logical(1))))
  expect_true(all(vapply(seq_along(res_4), function(i) {
    grepl(sprintf("CHUNK_%s", sprintf("%02d", i)), res_4[[i]], fixed = TRUE) }, logical(1))))

  # scenario: all - plotlist, linklist and dwn_list - without names
  linklist_noname <- linklist
  names(linklist_noname) <- NULL
  dwnlist_noname <- dwnlist
  names(dwnlist_noname) <- NULL

  res_5 <- prep_plot_chunk(plt_list = plotlist_noname,
                           link_list = linklist_noname,
                           dwn_list = dwnlist_noname,
                           chunk_name = "iris")
  expect_is(res_5, "list")
  expect_length(res_5, NROW(plotlist))
  expect_true(all(vapply(seq_along(res_5),
                         function(i) grepl(sprintf("### %s", i), res_5[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(res_5), function(i) grepl("_blank", res_5[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(res_5), function(i) grepl("download>", res_5[[i]]), logical(1))))

  # scenario: linklist with NA
  dwnlist_NA <- dwnlist
  dwnlist_NA[2] <- NA
  res_6 <- prep_plot_chunk(plt_list = plotlist,
                           chunk_name = "iris",
                           link_list = linklist,
                           dwn_list = dwnlist_NA,
                           header_level = 2)
  expect_is(res_6, "list")
  expect_length(res_6, NROW(plotlist))
  expect_true(all(vapply(seq_along(res_6), function(i) {
    grepl(sprintf("## %s", names(plotlist)[i]), res_6[[i]]) }, logical(1))))
  expect_true(all(vapply(seq_along(res_6), function(i) {
    grepl(sprintf("iris_%s", sprintf("%02d", i)), res_6[[i]], fixed = TRUE) }, logical(1))))
  expect_true(all(vapply(seq_along(res_6), function(i) grepl("_blank", res_6[[i]]), logical(1))))
  expect_equal(sum(vapply(seq_along(res_6), function(i) {
    grepl("download>", res_6[[i]]) }, logical(1))), 2)

  # scenario: plot names has spaces
  plotlist_lng <- lapply(sort(unique(iris$Sepal.Length)), function(sl) {
    ggplot2::ggplot(iris[iris$Sepal.Length == sl, c("Petal.Length", "Petal.Width", "Species")]) +
      ggplot2::geom_point(ggplot2::aes(x = Petal.Length, y = Petal.Width, color = Species))
  })
  names(plotlist_lng) <- sprintf("Sepal.Length %s (%s of %s)",
                                 sort(unique(iris$Sepal.Length)),
                                 seq_along(names(plotlist_lng)),
                                 rep(NROW(plotlist_lng), NROW(plotlist_lng)))

  res_7 <- prep_plot_chunk(plt_list = plotlist_lng,
                           chunk_name = "iris",
                           header_level = 2)
  expect_is(res_7, "list")
  expect_length(res_7, NROW(plotlist_lng))
  expect_true(all(vapply(seq_along(res_7), function(i) {
    grepl(sprintf("## %s", names(plotlist_lng)[i]), res_7[[i]], fixed = TRUE) }, logical(1))))
  expect_true(all(vapply(seq_along(res_7), function(i) {
    grepl(sprintf("iris_%s", sprintf("%03d", i)), res_7[[i]], fixed = TRUE) }, logical(1))))

  expect_error(prep_plot_chunk(plt_list = iris, chunk_name = "iris"),
               "Assertion on 'plt_list' failed: Must be of type 'list'")
  expect_error(prep_plot_chunk(plt_list = plotlist, chunk_name = 123),
               "Assertion on 'chunk_name' failed: Must be of type 'string'")
  expect_error(prep_plot_chunk(plt_list = plotlist,
                               chunk_name = "iris",
                               link_list = unique(iris$Species)),
               "Assertion on 'link_list' failed: Must be of type 'list'")
  expect_error(prep_plot_chunk(plt_list = plotlist,
                               chunk_name = "iris",
                               header_level = "1"),
               "Assertion on 'header_level' failed: Must be of type 'single integerish value'")
  expect_error(prep_plot_chunk(plt_list = plotlist,
                               chunk_name = "iris",
                               tabset_options = 2),
               "Assertion on 'tabset_options' failed: Must be of type 'character'")

  # nested plotlist
  plotlist_nest <- list(someCategory = c(plotlist), anotherCategory = c(plotlist))
  linklist_nest <- list(someCategory = c(linklist), anotherCategory = c(linklist))

  res_1n <- prep_plot_chunk(plt_list = plotlist_nest,
                            chunk_name = "iris") # default
  expect_is(res_1n, "list")
  expect_length(res_1n, NROW(plotlist_nest))
  expect_true(all(vapply(res_1n, function(i) is.character(i), logical(1))))
  expect_length(res_1n, NROW(plotlist_nest))
  expect_equal(unlist(lapply(seq_along(res_1n), function(i) sum(grepl("####", res_1n[[i]])))),
               c(NROW(plotlist_nest[[1]]), NROW(plotlist_nest[[2]])))
  expect_equal(sum(unlist(lapply(seq_along(res_1n),
                                 function(i) grepl("\\{.tabset .tabset-dropdown\\}", res_1n[[i]])))),
               NROW(plotlist_nest))

  res_2n <- prep_plot_chunk(plt_list = plotlist_nest,
                            link_list = linklist_nest,
                            chunk_name = "iris",
                            tabset_options = NULL)
  expect_equal(unlist(lapply(seq_along(res_2n), function(i) sum(grepl("####", res_2n[[i]])))),
               c(NROW(plotlist_nest[[1]]), NROW(plotlist_nest[[2]])))
  expect_equal(unlist(lapply(seq_along(res_2n), function(i) sum(grepl("a href", res_2n[[i]])))),
               c(NROW(linklist_nest[[1]]), NROW(linklist_nest[[2]])))
  expect_equal(
    vapply(seq_along(res_2n), function(i) {
      sum(grepl(sprintf("### %s\n\n", names(plotlist_nest)[i]), res_2n[[i]])) }, numeric(1)),
    c(1, 1)) # headers

  # scenario: incomplete list of links
  linklist_nest_incom <- list(someCategory = c(linklist[2:3]), anotherCategory = c(linklist))
  tab_opt <- c("tabset", "tabset-fade", "tabset-pills")
  res_3n <- prep_plot_chunk(plt_list = plotlist_nest,
                            link_list = linklist_nest_incom,
                            chunk_name = "iris",
                            tabset_options = tab_opt)
  expect_equal(sum(grepl(paste(tab_opt, collapse = " ."), unlist(res_3n))),
               NROW(plotlist_nest))
  expect_equal(unlist(lapply(seq_along(res_3n), function(i) sum(grepl("####", res_3n[[i]])))),
               c(NROW(plotlist_nest[[1]]), NROW(plotlist_nest[[2]])))
  expect_equal(unlist(lapply(seq_along(res_3n), function(i) sum(grepl("a href", res_3n[[i]])))),
               c(0, 0))

  # scenario: plotlist without names (partially)
  plotlist_nest_noname <- plotlist_nest
  names(plotlist_nest_noname) <- NULL
  res_4n <- prep_plot_chunk(plt_list = plotlist_nest,
                            link_list = linklist_nest,
                            chunk_name = "iris",
                            tabset_options = "unnumbered")
  expect_equal(unlist(lapply(seq_along(res_4n), function(i) sum(grepl("####", res_4n[[i]])))),
               c(NROW(plotlist_nest_noname[[1]]), NROW(plotlist_nest_noname[[2]])))
  expect_equal(unlist(lapply(seq_along(res_4n), function(i) sum(grepl("a href", res_4n[[i]])))),
               c(NROW(linklist_nest[[1]]), NROW(linklist_nest[[2]])))
  expect_equal(sum(unlist(lapply(seq_along(res_4n),
                                 function(i) grepl("\\{.unnumbered\\}", res_4n[[i]])))),
               NROW(plotlist_nest_noname))
})

test_that("prep_nested_plot_chunk works as expected", {
  mae <- gDRutils::get_synthetic_data("small")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")

  # help function
  plot_col <- function(tab_plt, norm_type, col = "red") {
    tab_plt <- data.table::melt(
      data = tab_plt[normalization_type == norm_type][, c("rId", "xc50", "x_mean", "x_max")],
      id = "rId")
    plt <- ggplot2::ggplot(tab_plt, ggplot2::aes(x = variable, y = value)) +
      ggplot2::geom_col(fill = col)
    return(plt)
  }

  # creating nested list with plots
  plotlist <- list()
  linklist <- list()
  dwnlist <- list()
  ls_color <- c("darkred", "orange", "darkcyan")
  for (drug in unique(dt_metrics$DrugName)) {
    for (cl in unique(dt_metrics$CellLineName)) {
      tab_plot <- dt_metrics[DrugName == drug & CellLineName == cl]

      plt_GR <- lapply(ls_color, function(col) plot_col(tab_plot, "GRV", col))
      names(plt_GR) <- sprintf("%s_%s", "GR", ls_color)
      plt_RV <- lapply(ls_color, function(col) plot_col(tab_plot, "RV", col))
      names(plt_RV) <- sprintf("%s_%s", "RV", ls_color)

      plotlist[[drug]][[cl]][["GR"]] <- plt_GR
      plotlist[[drug]][[cl]][["RV"]] <- plt_RV
    }
  }

  for (drug in unique(dt_metrics$DrugName)) {
    for (cl in unique(dt_metrics$CellLineName)) {
      link_GR <- lapply(ls_color, function(col) {
        name_GR <- sprintf("%s_%s", "GR", col)
        file.path("plot", paste0(name_GR, ".png"))
      })
      names(link_GR) <- sprintf("%s_%s", "GR", ls_color)
      link_RV <- lapply(ls_color, function(col) {
        name_RV <- sprintf("%s_%s", "RV", col)
        file.path("plot", paste0(name_RV, ".png"))
      })
      names(link_RV) <- sprintf("%s_%s", "RV", ls_color)

      linklist[[drug]][[cl]][["GR"]] <- link_GR
      linklist[[drug]][[cl]][["RV"]] <- link_RV

      dwn_GR <- lapply(ls_color, function(col) {
        name_GR <- sprintf("%s_%s", "GR", col)
        file.path("table", paste0(name_GR, ".xlsx"))
      })
      names(dwn_GR) <- sprintf("%s_%s", "GR", ls_color)
      dwn_RV <- lapply(ls_color, function(col) {
        name_RV <- sprintf("%s_%s", "RV", col)
        file.path("table", paste0(name_RV, ".xlsx"))
      })
      names(dwn_RV) <- sprintf("%s_%s", "RV", ls_color)

      dwnlist[[drug]][[cl]][["GR"]] <- dwn_GR
      dwnlist[[drug]][[cl]][["RV"]] <- dwn_RV
    }
  }
  no_plots_in_section <- NROW(unique(dt_metrics$CellLineName)) * NROW(c("GR", "RV")) * NROW(ls_color)

  res_1 <- prep_nested_plot_chunk(plt_list = plotlist,
                                  chunk_name = "metric_col") # default
  expect_is(res_1, "list")
  expect_length(res_1, NROW(plotlist))
  expect_length(res_1, NROW(unique(dt_metrics$DrugName)))
  expect_equal(sum(grepl("#####", res_1[[1]])), no_plots_in_section) # the lowest lvl with plots - default

  chunk_name_2 <- "CHUNK"
  res_2 <- prep_nested_plot_chunk(plt_list = plotlist,
                                  chunk_name = chunk_name_2,
                                  link_list = linklist,
                                  dwn_list = dwnlist,
                                  header_level = 1)
  expect_is(res_2, "list")
  expect_equal(sum(vapply(seq_along(res_2), function(i) grepl("# drug_", res_2[[i]][1]), logical(1))),
               NROW(res_2))
  expect_equal(sum(grepl(chunk_name_2, res_2[[1]])), no_plots_in_section)
  expect_equal(sum(grepl("####", res_2[[1]])), no_plots_in_section)
  expect_true(
    all(vapply(seq_along(res_2),
               function(i) sum(grepl("_blank", res_2[[i]])) == no_plots_in_section, logical(1)))) # link_list
  expect_true(
    all(vapply(seq_along(res_2),
               function(i) sum(grepl("download", res_2[[i]])) == no_plots_in_section, logical(1)))) # dwn_list

  linklist_noname <- linklist[1:5]
  names(linklist_noname) <- NULL
  res_3 <- prep_nested_plot_chunk(plt_list = plotlist[1:5],
                                  chunk_name = "metric_col",
                                  link_list = linklist_noname,
                                  dwn_list = dwnlist[1:3],
                                  header_level = 2)
  expect_is(res_3, "list")
  expect_equal(sum(vapply(seq_along(res_3), function(i) grepl("## drug_", res_3[[i]][1]), logical(1))),
               NROW(res_3))
  expect_equal(sum(grepl("#####", res_3[[1]])), no_plots_in_section)
  expect_false(
    all(vapply(seq_along(res_3),
               function(i) sum(grepl("_blank", res_3[[i]])) == no_plots_in_section, logical(1)))) # link_list
  expect_equal(
    sum(vapply(seq_along(res_3),
               function(i) sum(grepl("download", res_3[[i]])) == no_plots_in_section, logical(1))),
    3) # dwn_list only for three items

  expect_error(prep_nested_plot_chunk(plt_list = dt_metrics,
                                      chunk_name = "metric_col"),
               "Assertion on 'plt_list' failed: Must be of type 'list'")
  expect_error(prep_nested_plot_chunk(plt_list = plotlist,
                                      chunk_name = 123),
               "Assertion on 'chunk_name' failed: Must be of type 'string'")
  expect_error(prep_nested_plot_chunk(plt_list = plotlist,
                                      chunk_name = "metric_col",
                                      header_level = "1"),
               "Assertion on 'header_level' failed: Must be of type 'single integerish value'")
  expect_error(prep_nested_plot_chunk(plt_list = plotlist,
                                      chunk_name = "metric_col",
                                      header_level = 0),
               "Assertion on 'header_level' failed: Element 1 is not >= 1")
  expect_error(prep_nested_plot_chunk(plt_list = plotlist,
                                      chunk_name = "metric_col",
                                      link_list = 0),
               "Assertion on 'link_list' failed: Must be of type 'list'")
  expect_error(prep_nested_plot_chunk(plt_list = plotlist,
                                      chunk_name = "metric_col",
                                      dwn_list = "str"),
               "Assertion on 'dwn_list' failed: Must be of type 'list'")
})

test_that("prep_nested_plot_chunk titles the normalization types from the experiment type", {
  plt <- ggplot2::ggplot()
  plotlist <- list(drug_a = list(cl_a = list(RV = list(p = plt), GR = list(p = plt), NGR = list(p = plt))))
  # the headers of the third level, the one with the normalization type
  headers <- function(res) {
    lines <- unlist(strsplit(unlist(res), "\n", fixed = TRUE))
    tabset <- grepl(" {.tabset .tabset-dropdown}", lines, fixed = TRUE)
    sub(" {.tabset .tabset-dropdown}", "", lines[tabset], fixed = TRUE)
  }
  report_titles <- c("#### Relative Viability", "#### GR Value", "#### NGR")

  # the titles of the report; a normalization without a title has its id
  expect_identical(headers(prep_nested_plot_chunk(plotlist, "chunk")), report_titles)
  expect_identical(headers(prep_nested_plot_chunk(plotlist, "chunk", experiment_type = NULL)), report_titles)

  # the titles that a built-in experiment type declares in the registry, and the titles of the report for what
  # it does not declare
  registry_titles <- function(experiment_type) {
    paste("####", c(registry_label(experiment_type, "RV", "Relative Viability"),
                    registry_label(experiment_type, "GR", "GR Value"),
                    registry_label(experiment_type, "NGR", "NGR")))
  }
  expect_identical(headers(prep_nested_plot_chunk(plotlist, "chunk", experiment_type = sa_name)),
                   registry_titles(sa_name))
  expect_identical(headers(prep_nested_plot_chunk(plotlist, "chunk", experiment_type = time_course_name)),
                   registry_titles(time_course_name))
  # a type that is not registered gives a warning and the titles of the report
  expect_warning(res <- prep_nested_plot_chunk(plotlist, "chunk", experiment_type = "no-such-type"),
                 "'no-such-type' is not registered")
  expect_identical(headers(suppressWarnings(res)), report_titles)
  expect_error(prep_nested_plot_chunk(plotlist, "chunk", experiment_type = 1), "experiment_type")

  # a type that declares some of the ids: its labels, and the titles of the report for the others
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
    expect_identical(headers(prep_nested_plot_chunk(plotlist, "chunk", experiment_type = "gdrplots-test-part")),
                     c("#### Viability (relative)", "#### GR Value", "#### Normalized growth rate"))
  })

  # a label is data: it is escaped like the names
  gDRutils::with_experiment_types({
    gDRutils::register_fit_profile("gdrplots-test-md", slicing_cols = "normalization_type",
                                   slicing_values = "EI", input_assay = "Averaged")
    gDRutils::register_experiment_type(
      name = "gdrplots-test-md", key = "gdrplotsmd", nested_roles = "concentration",
      assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
      fit_profiles = "gdrplots-test-md",
      normalizations = list(list(id = "EI", label = "Inhibition *percent*", description = "Test",
                                 requires = character(0), direction = "higher_is_stronger", unit = "percent"))
    )
    res <- prep_nested_plot_chunk(list(drug_a = list(cl_a = list(EI = list(p = plt)))), "chunk",
                                  experiment_type = "gdrplots-test-md")
    expect_identical(headers(res), "#### Inhibition &#42;percent&#42;")
  })
})

test_that("escape_special_characters works as expected", {
  expect_equal(escape_special_characters("ABC:123"), "ABC[colon]123")
  expect_equal(escape_special_characters("AD_12"), "AD_12")
  expect_equal(escape_special_characters("AD#12"), "AD[hash]12")
  expect_equal(escape_special_characters("AD/12"), "AD[slash]12")

  expect_error(escape_special_characters(123), "Assertion on 'x' failed: Must be of type 'string'")
})

test_that("neutralize_spaces works as expected", {
  expect_equal(neutralize_spaces("GDC-123|Abc x G01234"), "GDC-123|Abc_x_G01234")
  expect_equal(neutralize_spaces("MNO-321P 789R YY#1 "), "MNO-321P_789R_YY#1")
  expect_equal(neutralize_spaces("drug_001 x drug_002", replacement = "."), "drug_001.x.drug_002")

  expect_error(neutralize_spaces(123), "Assertion on 'x' failed: Must be of type 'string'")
  expect_error(neutralize_spaces("ABC EF", replacement = 1),
               "Assertion on 'replacement' failed: Must be of type 'string'")
})

# Example ggplot object

p1 <- ggplot2::ggplot(ggplot2::mpg, ggplot2::aes(displ, hwy, color = class)) + ggplot2::geom_point()

# Example pheatmap object
mat <- matrix(rnorm(100), 10, 10)
pdf(NULL)
p2 <- pheatmap::pheatmap(mat)
dev.off()

test_that("estimate_plot_size works for ggplot object", {
  size <- estimate_plot_size(p1)
  expect_named(size, c("width", "height"))
  expect_equal(size[["width"]], 13.5)
  expect_equal(size[["height"]], 9.5)
})

test_that("estimate_plot_size works for pheatmap object", {
  size <- estimate_plot_size(p2)
  expect_named(size, c("width", "height"))
  expect_equal(size[["width"]], 15)
  expect_equal(size[["height"]], 11)
})

test_that("estimate_plot_size scales patchwork panel with number of plots", {
  panel_width <- .get_setting("PATCHWORK_PANEL_WIDTH")
  panel_height <- .get_setting("PATCHWORK_PANEL_HEIGHT")

  # 20 plots in 2 columns, as in heatmap_combo_with_isoref_panel_independent
  pw_20 <- patchwork::wrap_plots(rep(list(p1), 20), ncol = 2)
  size_20 <- estimate_plot_size(pw_20)
  expect_named(size_20, c("width", "height"))
  expect_equal(size_20[["width"]], max(10, 2 * panel_width))
  expect_equal(size_20[["height"]], 10 * panel_height)

  # no layout given: patchwork default, ceiling(sqrt(n)) columns
  pw_2 <- p1 + p1
  size_2 <- estimate_plot_size(pw_2)
  expect_equal(size_2[["width"]], max(10, 2 * panel_width))
  expect_equal(size_2[["height"]], max(6, panel_height))
})

test_that("estimate_plot_size handles invalid inputs", {
  invalid_plot <- list()
  expect_error(estimate_plot_size(invalid_plot),
               "Assertion on 'plt' failed: Must inherit from class 'ggplot'/'pheatmap', but has class 'list'.")

  pdf(NULL)
  invalid_plot_2 <- plot(1:10, 1:10, cex = 2, pch = 20, col = "pink")
  dev.off()
  expect_error(estimate_plot_size(invalid_plot_2),
               "Assertion on 'plt' failed: Must inherit from class 'ggplot'/'pheatmap'")

  invalid_base_width <- -5
  expect_error(estimate_plot_size(p1, base_width = invalid_base_width),
               "Assertion on 'base_width' failed: Element 1 is not >= 0.")

  invalid_base_height <- -5
  expect_error(estimate_plot_size(p1, base_height = invalid_base_height),
               "Assertion on 'base_height' failed: Element 1 is not >= 0.")

  invalid_scale_factor <- -0.5
  expect_error(estimate_plot_size(p1, scale_factor = invalid_scale_factor),
               "Assertion on 'scale_factor' failed: Element 1 is not >= 0.")
})


test_that("save_plot saves ggplot2 object in a correct format", {
  temp_dir <- tempdir()
  file_path <- file.path(temp_dir, "test_plot")

  save_plot(p1, file_path)
  expect_true(file.exists(paste0(file_path, ".svg")))
  save_plot(p1, file_path, "png")
  expect_true(file.exists(paste0(file_path, ".png")))
  save_plot(p1, file_path, "pdf")
  expect_true(file.exists(paste0(file_path, ".pdf")))
})

test_that("save_plot throws error for unsupported plot type", {
  p <- list()  # Not a ggplot2 or pheatmap object
  temp_dir <- tempdir()
  file_path <- file.path(temp_dir, "test_plot")

  expect_error(save_plot(p, file_path, "svg"),
               "Assertion on 'plt' failed")
})

test_that("save_plot throws error for non-existent directory", {
  p <- ggplot2::ggplot(datasets::mtcars, ggplot2::aes(mpg, wt)) + ggplot2::geom_point()
  file_path <- "non_existent_directory/test_plot"

  expect_error(save_plot(p, file_path, "svg"), "The specified directory does not exist.")
})

test_that("get_r_file_path works as expected", {
  r_path <- "test-helpers-rmd.R"
  ca1 <- c("a",
           "b=3",
           paste0("--file=", r_path),
           "--file-path-ext=1234")

  a_path <- system.file(package = "gDRplots", "DESCRIPTION")
  ca2 <- c("a", "b=3", paste0("--file=", a_path), "--file-path-ext=1234")

  mockery::stub(
    where = get_r_file_path,
    what = "commandArgs",
    how = function() {
      ca1
    },
    depth = 1
  )
  fr_path <- get_r_file_path(test_mode = TRUE)
  checkmate::test_file_exists(fr_path)
  expect_identical(fr_path, tools::file_path_as_absolute(fr_path))
  expect_false(fr_path == r_path)

  mockery::stub(
    where = get_r_file_path,
    what = "commandArgs",
    how = function() {
      ca2
    },
    depth = 1
  )
  fa_path <- get_r_file_path(test_mode = TRUE)
  checkmate::test_file_exists(fa_path)
  expect_identical(fa_path, tools::file_path_as_absolute(fa_path))
  expect_identical(fa_path, a_path)

  expect_error(get_r_file_path(test_mode = 1),
               "Assertion on 'test_mode' failed")
})

test_that("prep_double_table_chunk works as expected", {
  nested_tables <- list(
    CellLine1 = list(MetricA = mtcars[1:5, ],
                     MetricB = mtcars[6:10, ]),
    CellLine2 = list(MetricC = iris[1:5, ],
                     MetricD = iris[6:10, ])
  )

  download_link <- lapply(names(nested_tables), function(nm) {
    file.path("tables", paste0("cgs_tables_RV__", nm, ".xlsx"))
  })
  names(download_link) <- names(nested_tables)

  res_1 <- prep_double_table_chunk(tbl_list = nested_tables,
                                   chunk_name = "nested_tables")
  expect_is(res_1, "list")
  expect_length(res_1, NROW(nested_tables))
  expect_true(all(vapply(seq_along(res_1), function(i) all(grepl("###", res_1[[i]])), logical(1))))
  expect_equal(
    vapply(seq_along(res_1),
           function(i) sum(grepl(sprintf("### %s", names(nested_tables)[i]), res_1[[i]])), numeric(1)),
    c(1, 1)) # headers
  expect_equal(
    vapply(seq_along(res_1),
           function(i) sum(grepl("DT::formatRound", res_1[[i]])), numeric(1)),
    vapply(seq_along(nested_tables), function(i) NROW(nested_tables[[i]]), numeric(1)))

  res_2 <- prep_double_table_chunk(tbl_list = nested_tables,
                                   chunk_name = "nested_tables",
                                   dwn_list = download_link,
                                   header_level = 4,
                                   tabset_options = "tabset")
  expect_is(res_2, "list")
  expect_true(all(vapply(seq_along(res_1), function(i) all(grepl("####", res_2[[i]])), logical(1))))
  expect_equal(
    vapply(seq_along(res_2),
           function(i) sum(grepl("\\{\\.tabset\\}", res_2[[i]])), numeric(1)), c(1, 1)) # headers
  expect_equal(
    vapply(seq_along(res_2),
           function(i) sum(grepl("download>", res_2[[i]])), numeric(1)), c(1, 1)) # dwn_list

  download_link_noname <- download_link
  names(download_link_noname) <- NULL
  res_3 <- prep_double_table_chunk(nested_tables,
                                   chunk_name = "dt_tables",
                                   dwn_list = download_link_noname,
                                   header_level = 2,
                                   tabset_options = NULL)
  expect_is(res_3, "list")
  expect_equal(
    vapply(seq_along(res_3),
           function(i) sum(grepl(sprintf("## %s \n\n", names(nested_tables)[i]), res_3[[i]])), numeric(1)),
    c(1, 1)) # headers
  expect_equal(
    vapply(seq_along(res_3),
           function(i) sum(grepl("download>", res_3[[i]])), numeric(1)), c(0, 0)) # lack of dwn_list

  # sorting opts
  res_4 <- prep_double_table_chunk(tbl_list = nested_tables,
                                   chunk_name = "nested_tables",
                                   sorting_opts = c("Sepal.Length", "-gear"))
  expect_is(res_4, "list")
  expect_true(all(grepl("order", res_4)))
  expect_true(all(grepl(sprintf('(%sL, "desc")', which(colnames(mtcars) == "gear")), res_4[[1]][2:3])))
  expect_true(all(grepl(sprintf('(%sL, "asc")', which(colnames(iris) == "Sepal.Length")), res_4[[2]][2:3])))

  res_5 <- prep_double_table_chunk(tbl_list = nested_tables,
                                   chunk_name = "nested_tables",
                                   sorting_opts = c("-non_existen_col"))
  expect_is(res_5, "list")
  expect_false(all(grepl("order", res_5)))

  expect_error(prep_double_table_chunk(tbl_list = data.table::data.table(iris), chunk_name = "iris"),
               "Assertion on 'tbl_list' failed: Must be of type 'list'")
  expect_error(prep_double_table_chunk(tbl_list = nested_tables, chunk_name = 123),
               "Assertion on 'chunk_name' failed: Must be of type 'string'")
  expect_error(prep_double_table_chunk(tbl_list = nested_tables,
                                       chunk_name = "nested_tables",
                                       dwn_list = unique(iris$Species)),
               "Assertion on 'dwn_list' failed: Must be of type 'list'")
  expect_error(prep_double_table_chunk(tbl_list = nested_tables,
                                       chunk_name = "nested_tables",
                                       header_level = "1"),
               "Assertion on 'header_level' failed: Must be of type 'single integerish value'")
  expect_error(prep_double_table_chunk(tbl_list = nested_tables,
                                       chunk_name = "nested_tables",
                                       tabset_options = 2),
               "Assertion on 'tabset_options' failed: Must be of type 'character'")
  expect_error(prep_double_table_chunk(tbl_list = nested_tables,
                                       chunk_name = "nested_tables",
                                       sorting_opts = 2),
               "Assertion on 'sorting_opts' failed: Must be of type 'character'")
})

test_that("create_zoom_link works as expected", {
  i_path <- "./folder/file.png"
  zoom_txt <- "Click to see bigger picture"

  res_1 <- create_zoom_link(img_path = i_path) # default
  expect_true(grepl(i_path, res_1))
  expect_true(grepl("a href", res_1))
  expect_true(grepl("Zoom In for Details", res_1))

  res_2 <- create_zoom_link(img_path = i_path, link_txt = zoom_txt)
  expect_true(grepl(i_path, res_2))
  expect_true(grepl("_blank", res_2))
  expect_true(grepl(zoom_txt, res_2))

  res_3 <- create_zoom_link(img_path = NA, link_txt = zoom_txt)
  expect_equal(res_3, "")
  expect_false(grepl("_blank", res_3))
  expect_false(grepl(zoom_txt, res_3))

  expect_error(create_zoom_link(img_path = 1),
               "Assertion on 'img_path' failed: Must be of type 'string'")
  expect_error(create_zoom_link(img_path = c("A", "B")),
               "Assertion on 'img_path' failed: Must have length 1")
  expect_error(create_zoom_link(img_path = i_path,
                                link_txt = 123),
               "Assertion on 'link_txt' failed: Must be of type 'string'")
})

test_that("create_download_link works as expected", {
  file_path <- "./folder/file.xlsx"
  dwn_txt <- "Click to download"

  res_1 <- create_download_link(dwn_path = file_path) # default
  expect_true(grepl(file_path, res_1))
  expect_true(grepl("download", res_1))
  expect_true(grepl("Download Table", res_1))

  res_2 <- create_download_link(dwn_path = file_path, link_txt = dwn_txt)
  expect_true(grepl(file_path, res_2))
  expect_true(grepl("download", res_2))
  expect_true(grepl(dwn_txt, res_2))

  res_3 <- create_download_link(dwn_path = NA, link_txt = dwn_txt)
  expect_equal(res_3, "")
  expect_false(grepl("download", res_3))
  expect_false(grepl(dwn_txt, res_3))

  expect_error(create_download_link(dwn_path = 1),
               "Assertion on 'dwn_path' failed: Must be of type 'string'")
  expect_error(create_download_link(dwn_path = c("A", "B")),
               "Assertion on 'dwn_path' failed: Must have length 1")
  expect_error(create_download_link(dwn_path = file_path,
                                    link_txt = 123),
               "Assertion on 'link_txt' failed: Must be of type 'string'")
})

test_that("prep_filename_path works as expected", {
  # simple list
  plotlist <- lapply(unique(iris$Species), function(iris_name) {
    ggplot2::ggplot(iris[iris$Species == iris_name, c("Sepal.Length", "Sepal.Width")]) +
      ggplot2::geom_point(ggplot2::aes(x = Sepal.Length, y = Sepal.Width))
  })
  names(plotlist) <- unique(iris$Species)


  res_1 <- prep_filename_path(plt_list = plotlist) # default
  expect_equal(names(res_1), names(plotlist))
  expect_equal(unlist(res_1, use.names = FALSE), names(plotlist))

  prefix_i <- "iris__"
  path_i <- file.path(".", "plots")
  format_i <- "png"
  res_2 <- prep_filename_path(plt_list = plotlist,
                              prefix = prefix_i,
                              path_file = path_i)
  expect_equal(names(res_2), names(plotlist))
  expect_true(all(vapply(seq_along(res_2), function(i) grepl(prefix_i, res_2[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(res_2), function(i) grepl(path_i, res_2[[i]]), logical(1))))

  # scenario: list without name
  noname_plotlist <- plotlist
  names(noname_plotlist) <- NULL
  res_3 <- prep_filename_path(plt_list = noname_plotlist,
                              prefix = prefix_i,
                              file_format = format_i)
  expect_equal(names(res_3), as.character(seq_along(plotlist)))
  expect_true(all(vapply(seq_along(res_3), function(i) grepl(prefix_i, res_3[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(res_3), function(i) grepl(format_i, res_3[[i]]), logical(1))))

  # nested list
  nested_plotlist <- list()
  for (species in unique(iris$Species)) {
    nested_plotlist[[species]] <- list()
    nested_plotlist[[species]][["Sepal"]] <-
      ggplot2::ggplot(iris[iris$Species == species, ],
                      ggplot2::aes(x = Sepal.Length, y = Sepal.Width)) + ggplot2::geom_point()
    nested_plotlist[[species]][["Petal"]] <-
      ggplot2::ggplot(iris[iris$Species == species, ],
                      ggplot2::aes(x = Petal.Length, y = Petal.Width)) + ggplot2::geom_point()
  }

  res_4 <- prep_filename_path(plt_list = nested_plotlist)
  expect_equal(names(res_4), names(nested_plotlist))
  expect_true(all(
    vapply(seq_along(res_4),
           function(i) all(names(res_4[[i]]) == names(nested_plotlist[[i]])), logical(1))))
  expect_true(all(
    vapply(seq_along(res_4),
           function(i) all(names(res_4[[i]]) == unlist(res_4[[i]], use.names = FALSE)), logical(1))))

  path_t <- file.path(".", "tables")
  format_t <- "xlsx"
  res_5 <- prep_filename_path(plt_list = nested_plotlist,
                              path_file = path_t,
                              file_format = format_t)
  expect_equal(names(res_5), names(nested_plotlist))
  expect_true(all(vapply(seq_along(unlist(res_5)), function(i) grepl(path_t, unlist(res_5)[[i]]), logical(1))))
  expect_true(all(vapply(seq_along(unlist(res_5)), function(i) grepl(format_t, unlist(res_5)[[i]]), logical(1))))

  # scenario: list without name
  noname_nested_plotlist <- nested_plotlist
  names(noname_nested_plotlist) <- NULL
  res_6 <- prep_filename_path(plt_list = noname_nested_plotlist,
                              prefix = prefix_i)
  expect_equal(names(res_6), as.character(seq_along(nested_plotlist)))
  expect_true(all(vapply(seq_along(unlist(res_6)), function(i) grepl(prefix_i, unlist(res_6)[[i]]), logical(1))))

  # scenario: nested level without names
  noname_nested_plotlist_2 <- nested_plotlist
  names(noname_nested_plotlist_2[[3]]) <- NULL
  names(noname_nested_plotlist_2) <- LETTERS[1:3]
  res_7 <- prep_filename_path(plt_list = noname_nested_plotlist_2)
  expect_equal(names(res_7), names(noname_nested_plotlist_2))
  expect_true(all(
    vapply(seq_along(res_7),
           function(i) all(names(res_7[[i]]) == as.character(names(noname_nested_plotlist_2[[i]]))), logical(1))))

  expect_error(prep_filename_path(plt_list = data.table::data.table()),
               "Assertion on 'plt_list' failed: Must be of type 'list'")
  expect_error(prep_filename_path(plt_list = plotlist,
                                  prefix = 1),
               "Assertion on 'prefix' failed: Must be of type 'string'")
  expect_error(prep_filename_path(plt_list = plotlist,
                                  path_file = file.path()),
               "Assertion on 'path_file' failed: Must have length 1.")
  expect_error(prep_filename_path(plt_list = plotlist,
                                  path_file = 123),
               "Assertion on 'path_file' failed: Must be of type 'string'")
  expect_error(prep_filename_path(plt_list = plotlist,
                                  file_format = TRUE),
               "Assertion on 'file_format' failed: Must be of type 'string'")
})


test_that("generate_datatable works as expected", {
  dt_iris <- data.table::data.table(iris)
  result_dt <- generate_datatable(dt_iris)
  expect_s3_class(result_dt, "datatables")
  expect_equal(result_dt[["width"]], "100%") # default
  expect_true(result_dt[["x"]][["options"]][["scrollX"]]) # default
  expect_equal(result_dt[["x"]][["options"]][["dom"]], "ftip") # default

  result_DF <- generate_datatable(S4Vectors::DataFrame(iris))
  expect_s3_class(result_DF, "datatables")
  expect_equal(result_DF, result_dt)

  page_len <- 5
  result_custom_options <- generate_datatable(dt_iris,
                                              options = list(scrollX = TRUE, pageLength = page_len))
  expect_s3_class(result_custom_options, "datatables")
  expect_equal(result_custom_options[["x"]][["options"]][["pageLength"]], page_len)

  cap_str <- "Iris Dataset"
  result_with_caption <- generate_datatable(dt_iris,
                                            caption = cap_str)
  expect_s3_class(result_with_caption, "datatables")
  expect_true(grepl(cap_str, result_with_caption[["x"]][["caption"]]))

  dom_str <- "t"
  result_only_table <- generate_datatable(dt_iris,
                                          options = list(scrollX = TRUE, dom = dom_str))
  expect_s3_class(result_only_table, "datatables")
  expect_equal(result_only_table[["x"]][["options"]][["dom"]], dom_str)

  ls_col <- c("Sepal.Length", "Sepal.Width")
  result_with_rounding <- generate_datatable(dt_iris,
                                             col_to_round = ls_col,
                                             digits = 0)
  expect_s3_class(result_with_rounding, "datatables")
  expect_equal(result_with_rounding[["x"]][["data"]][[ls_col[1]]],
               as.integer(result_with_rounding[["x"]][["data"]][[ls_col[1]]]))
  expect_equal(result_with_rounding[["x"]][["data"]][[ls_col[2]]],
               as.integer(result_with_rounding[["x"]][["data"]][[ls_col[2]]]))

  expect_error(
    generate_datatable(matrix(1:10, ncol = 2)),
    "Assertion failed"
  )
  expect_error(
    generate_datatable(dt_iris, options = "invalid_options"),
    "Assertion on 'options' failed: Must be of type 'list'"
  )
  expect_error(
    generate_datatable(dt_iris, width = 100),
    "Assertion on 'width' failed: Must be of type 'string'"
  )
  expect_error(
    generate_datatable(dt_iris, width = "100pt"),
    "Assertion on 'width' failed: Must comply to pattern"
  )
  expect_error(
    generate_datatable(dt_iris, col_to_round = "Species"),
    "Assertion on 'col_to_round' failed: Must be a subset of "
  )
  expect_error(
    generate_datatable(dt_iris, digits = "2"),
    "Assertion on 'digits' failed: Must be of type 'number'"
  )
})

test_that("prep_assoc_summary works as expected", {
  d_path <- system.file("testdata", package = "gDRplots")
  ls_RV <- list.files(d_path, pattern = "tab_assoc_RV")
  ls_GR <- list.files(d_path, pattern = "tab_assoc_GR")

  tab_1 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = ls_RV)
  expect_is(tab_1, "data.table")
  expect_true(all(unique(tab_1$src) %in% ls_RV))
  expect_true(all(tab_1$q_value < 0.05))
  expect_true(NROW(unique(tab_1[, .SD, .SDcols = c("feature", "response")])) == NROW(tab_1))
  expect_true(all(grepl("RV_gDR", tab_1$response)))

  tab_1_ls <- prep_assoc_summary(dir_path = d_path,
                                 ls_file = ls_RV,
                                 as_list = TRUE)
  expect_is(tab_1_ls, "list")
  expect_true(NROW(data.table::rbindlist(tab_1_ls)) == NROW(tab_1))

  tab_2 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = ls_RV,
                              alpha = 0.01)
  expect_is(tab_2, "data.table")
  expect_true(all(tab_2$q_value < 0.01))
  expect_equal(tab_2, tab_1[q_value < 0.01, ])
  expect_true(all(grepl("RV_gDR", tab_2$response)))

  tab_3 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = ls_RV,
                              n_stat_sig_row = 5)
  expect_is(tab_3, "data.table")
  expect_true(all(unique(tab_3$src) %in% ls_RV))
  expect_true(all(tab_3$q_value < 0.05))
  expect_equal(tab_3, stats::na.omit(tab_1[, .SD[1:5], src][, .SD, .SDcols = names(tab_3)]))

  tab_4 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = "")
  expect_null(tab_4)

  ls_tab <- c("tabA.xlsx", "tabB.xlsx", "tabC.xlsx")
  tab_5 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = ls_tab)
  expect_is(tab_5, "data.table")
  expect_length(tab_5, 0)

  tab_6 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = ls_GR)
  expect_is(tab_6, "data.table")
  expect_true(all(unique(tab_6$src) %in% ls_GR))
  expect_true(all(tab_6$q_value < 0.05))
  expect_true(NROW(unique(tab_6[, .SD, .SDcols = c("feature", "response")])) == NROW(tab_6))
  expect_true(all(grepl("GR_gDR", tab_6$response)))

  tab_6_ls <- prep_assoc_summary(dir_path = d_path,
                                 ls_file = ls_GR,
                                 as_list = TRUE)
  expect_is(tab_6_ls, "list")
  expect_true(NROW(data.table::rbindlist(tab_6_ls)) == NROW(tab_6))

  tab_7 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = ls_GR,
                              alpha = 0.01)
  expect_is(tab_7, "data.table")
  expect_true(all(tab_7$q_value < 0.01))
  expect_equal(tab_7, tab_6[q_value < 0.01, ])
  expect_true(all(grepl("GR_gDR", tab_7$response)))

  tab_8 <- prep_assoc_summary(dir_path = d_path,
                              ls_file = ls_GR,
                              n_stat_sig_row = 2)
  expect_is(tab_8, "data.table")
  expect_true(all(unique(tab_8$src) %in% ls_GR))
  expect_true(all(tab_8$q_value < 0.05))
  expect_equal(tab_8, stats::na.omit(tab_6[, .SD[1:2], src][, .SD, .SDcols = names(tab_8)]))

  expect_message({
    tab_9 <- prep_assoc_summary(dir_path = d_path,
                                ls_file = ls_RV,
                                read_file_fun = qs2::qs_read)
  }, "Could not read file")
  expect_is(tab_9, "data.table")
  expect_length(tab_9, 0)

  expect_error(prep_assoc_summary(dir_path = "wrong_path",
                                  ls_file = ls_tab),
               "Assertion on 'dir_path' failed:")
  expect_error(prep_assoc_summary(dir_path = d_path,
                                  ls_file = NULL),
               "Assertion on 'ls_file' failed: Must be of type 'character'")
  expect_error(prep_assoc_summary(dir_path = d_path,
                                  ls_file = ls_RV,
                                  alpha = "0.05"),
               "Assertion on 'alpha' failed: Must be of type 'number'")
  expect_error(prep_assoc_summary(dir_path = d_path,
                                  ls_file = ls_RV,
                                  n_stat_sig_row = "all"),
               "Assertion on 'n_stat_sig_row' failed: Must be of type 'number'")
  expect_error(prep_assoc_summary(dir_path = d_path,
                                  ls_file = ls_RV,
                                  as_list = "TRUE"),
               "Assertion on 'as_list' failed: Must be of type 'logical flag'")
})


# The reference datasets carry the provenance of the pipeline run that made them;
# the tests below record their own, so they start from an object without it
.small_without_provenance <- function() {
  mae <- gDRutils::get_synthetic_data("small")
  for (e in names(mae)) {
    se <- mae[[e]]
    S4Vectors::metadata(se)$provenance <- NULL
    mae[[e]] <- se
  }
  mae
}

# Provenance as gDRimport and gDRcore record it, built from these values so the
# expected descriptions below follow from them
.prov <- list(
  pcutoff = 0.1,
  readout = "ReadoutValue",
  masked = list(n_wells = 7L, n_flag_missing = 2L, n_pairs = 3L),
  gr = list(n_pairs = c(day0 = 0L, ref_div_time = 90L, none = 10L), no_gr_cell_lines = "cellline_BA"),
  series_identifiers = "Concentration",
  periods = list(early = c(0, 48), late = c(48, 96)),
  normalization_map = c(early = "None", late = "early"),
  import = list(
    gDRimport = "1.11.9",
    instrument = "EnVision",
    files = data.frame(
      role = c("manifest", "template", "template", "results", "results"),
      name = c("manifest.xlsx", "trt_1.xlsx", "trt_2.xlsx", "res_1.xlsx", "res_2.xlsx"),
      size = c(100, 200, 200, 300, 300),
      md5 = letters[1:5]
    ),
    corrections = list(untreated_tags_standardized = 320L, cells_filled_with_zero = 4L)
  )
)

.se_with_provenance <- function() {
  se <- .small_without_provenance()[["single-agent"]]
  se <- purrr::quietly(gDRutils::apply_fit)(
    se = se,
    fit_fn = gDRutils::fit_drug_response_metrics,
    data_type = "single-agent",
    output_assay = "Metrics",
    fit_source = "gDR",
    native = TRUE,
    fit_args = list(pcutoff = .prov$pcutoff)
  )$result
  se <- gDRutils::record_processing_step(se = se, step = "import", settings = .prov$import)
  se <- gDRutils::record_processing_step(
    se = se,
    step = "create",
    settings = list(readout = .prov$readout, masked = .prov$masked)
  )
  se <- gDRutils::record_processing_step(
    se = se,
    step = "normalize",
    settings = list(gr = .prov$gr),
    fns = list(control_mean_fxn = function(x) {
      mean(x, trim = 0.25)
    })
  )
  se <- gDRutils::record_processing_step(
    se = se,
    step = "average",
    settings = list(series_identifiers = .prov$series_identifiers)
  )
  gDRutils::record_processing_step(
    se = se,
    step = "growth_rates",
    settings = list(periods = .prov$periods, normalization_map = .prov$normalization_map),
    fns = list(rate_fn = gDRutils::set_fit_fn_info(function(dt) 0, description = "Slope per well"))
  )
}


test_that("get_provenance_tables lists fits and describes processing steps", {
  mae <- .small_without_provenance()
  mae[["single-agent"]] <- .se_with_provenance()

  tables <- get_provenance_tables(mae)

  expect_identical(tables$fits$experiment, "single-agent")
  expect_identical(tables$fits$fn, sprintf(
    "gDRutils::fit_drug_response_metrics (%s)", as.character(utils::packageVersion("gDRutils"))
  ))
  expect_identical(tables$fits$settings, sprintf("pcutoff = %s", .prov$pcutoff))
  expect_match(tables$fits$model, "log-logistic")
  expect_identical(tables$fits$solver, "drc")
  metrics <- gDRutils::convert_se_assay_to_dt(mae[["single-agent"]], "Metrics")
  expect_identical(tables$fits$fit_id, unique(as.character(metrics$fit_id)))

  steps <- stats::setNames(tables$steps$description, tables$steps$step)
  expect_identical(names(steps), c("import", "create", "normalize", "average", "growth_rates"))
  expect_identical(steps[["import"]], sprintf(
    paste(
      "5 input files (1 manifest, 2 template, 2 results) read with %s, gDRimport %s.",
      "%d untreated tags rewritten as the standard tag. %d empty plate cells filled with 0."
    ),
    .prov$import$instrument, .prov$import$gDRimport,
    .prov$import$corrections$untreated_tags_standardized, .prov$import$corrections$cells_filled_with_zero
  ))
  expect_identical(steps[["create"]], sprintf(
    "Readout: %s. %d masked wells were removed (%d drug x cell line pairs). %d of them had no masked flag.",
    .prov$readout, .prov$masked$n_wells, .prov$masked$n_pairs, .prov$masked$n_flag_missing
  ))
  expect_match(steps[["normalize"]], sprintf(
    "from the reference division time for %d, not computed for %d",
    .prov$gr$n_pairs[["ref_div_time"]], .prov$gr$n_pairs[["none"]]
  ), fixed = TRUE)
  expect_match(steps[["normalize"]], sprintf("No GR value for: %s.", .prov$gr$no_gr_cell_lines), fixed = TRUE)
  expect_match(steps[["normalize"]], "Controls averaged with mean(x, trim = 0.25).", fixed = TRUE)
  expect_identical(steps[["average"]], sprintf("Replicates averaged per %s.", .prov$series_identifiers))
  expect_match(steps[["growth_rates"]], "Growth rate per well and window: Slope per well.", fixed = TRUE)
  expect_match(steps[["growth_rates"]], "early = [0, 48), late = [48, 96)", fixed = TRUE)
  expect_match(steps[["growth_rates"]], "late -> early", fixed = TRUE)
})


test_that("get_provenance_tables gives the same rows for an SE, without the experiment column", {
  se <- .se_with_provenance()
  mae <- .small_without_provenance()
  mae[["single-agent"]] <- se

  tables_se <- get_provenance_tables(se)
  tables_mae <- get_provenance_tables(mae)

  expect_identical(
    names(tables_se$fits),
    c("assay", "fit_source", "fit_id", "fn", "solver", "settings", "model")
  )
  expect_identical(names(tables_se$steps), c("step", "description"))
  expect_equal(tables_se$fits, tables_mae$fits[, !"experiment"])
  expect_equal(tables_se$steps, tables_mae$steps[, !"experiment"])
})


test_that("get_provenance_tables separates fits under one fit_source, shows fit_source without fit_id", {
  se <- .se_with_provenance()
  se <- purrr::quietly(gDRutils::apply_fit)(
    se = se,
    fit_fn = gDRutils::fit_drug_response_metrics,
    data_type = "single-agent",
    output_assay = "Metrics",
    fit_source = "gDR",
    native = TRUE,
    slicing_values = "GR",
    fit_args = list(pcutoff = 0.5)
  )$result
  se <- gDRutils::record_fit_provenance(
    se = se,
    assay = "Metrics",
    fit_source = "PRISM",
    fn = function(se) se
  )

  fits <- get_provenance_tables(se)$fits
  gdr <- fits[fits$fit_source == "gDR", ]
  metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")

  expect_identical(NROW(gdr), 2L)
  expect_setequal(gdr$fit_id, unique(as.character(metrics$fit_id)))
  expect_setequal(gdr$settings, c(sprintf("pcutoff = %s", .prov$pcutoff), "pcutoff = 0.5"))
  expect_identical(fits$fit_id[fits$fit_source == "PRISM"], "PRISM")
  expect_identical(fits$solver[fits$fit_source == "PRISM"], "")
})


test_that("get_provenance_tables returns empty tables without provenance", {
  tables <- get_provenance_tables(.small_without_provenance())
  expect_identical(names(tables), c("fits", "steps"))
  expect_identical(NROW(tables$fits), 0L)
  expect_identical(
    names(tables$fits),
    c("experiment", "assay", "fit_source", "fit_id", "fn", "solver", "settings", "model")
  )
  expect_identical(NROW(tables$steps), 0L)
  expect_identical(names(tables$steps), c("experiment", "step", "description"))
  expect_error(get_provenance_tables(data.frame()), "MultiAssayExperiment")
})


test_that(".describe_import describes the files, the reader and the corrections", {
  expect_null(.describe_import(NULL))
  expect_identical(
    .describe_import(list(files = data.frame(role = "long_table"), instrument = "long_table")),
    "1 input file (1 long_table) read with long_table."
  )
  # PRISM data name their format instead of an instrument
  prism <- list(
    gDRimport = "1.11.9",
    source = list(format = "PRISM LEVEL5"),
    files = data.frame(role = c("prism_data", "meta_data"))
  )
  expect_identical(
    .describe_import(prism),
    "2 input files (1 prism_data, 1 meta_data) read with PRISM LEVEL5, gDRimport 1.11.9."
  )
  renamed <- list(corrections = list(template_sheets_renamed = "trt.xlsx: Drug -> Gnumber"))
  expect_identical(
    .describe_import(renamed),
    c("No input files recorded.", "Template sheets renamed: trt.xlsx: Drug -> Gnumber.")
  )
  # plates read without a barcode, as gDRimport records them since 1.11.10
  with_plates <- list(
    files = data.frame(role = "results"),
    instrument = "EnVision",
    corrections = list(plates_without_barcode = data.frame(
      file = "res.xlsx", plate = "2", header = NA_character_, used = NA_character_
    ))
  )
  expect_identical(
    .describe_import(with_plates),
    c("1 input file (1 results) read with EnVision.", "1 plate without a barcode skipped: res.xlsx, plate 2.")
  )
  expect_error(.describe_import("EnVision"), "list")
})


test_that(".describe_plates_without_barcode describes imported and skipped plates", {
  expect_null(.describe_plates_without_barcode(NULL))
  plates <- data.frame(
    file = c("res_1.xlsx", "res_1.xlsx", "res_2.xlsx"),
    plate = c("1", "2", "1"),
    header = c(NA, "", NA),
    used = c("BG123", NA, "BG456")
  )
  expect_identical(
    .describe_plates_without_barcode(plates),
    c(
      paste("2 plates without a barcode in the plate header imported as:",
            "BG123 (res_1.xlsx, plate 1), BG456 (res_2.xlsx, plate 1)."),
      "1 plate without a barcode skipped: res_1.xlsx, plate 2."
    )
  )
  expect_error(.describe_plates_without_barcode(data.frame(file = "res.xlsx")))
})


test_that(".describe_masked, .describe_gr and .describe_settings handle edge cases", {
  expect_null(.describe_masked(NULL))
  expect_identical(.describe_masked(list(n_wells = 0L)), "No masked wells were removed.")
  expect_identical(.describe_masked(list(n_wells = 2L)), "2 masked wells were removed.")
  expect_error(.describe_masked(list(n_wells = -1L)))

  expect_null(.describe_gr(NULL))
  expect_identical(
    .describe_gr(list(n_pairs = c(day0 = 5L, ref_div_time = 0L, none = 1L))),
    paste("GR values: from day 0 readouts for 5 drug x cell line pairs,",
          "from the reference division time for 0, not computed for 1.")
  )
  expect_error(.describe_gr(list(n_pairs = c(day0 = 5L))))

  expect_identical(.describe_settings(NULL), "No settings recorded.")
  expect_identical(.describe_settings(list(a = 1)), "Settings: a = 1.")
  long <- .describe_settings(list(a = strrep("x", 400)))
  expect_identical(nchar(long), 300L + nchar("Settings: ."))
  expect_match(long, "\\.\\.\\.\\.$")
})


test_that(".describe_fn_sentence uses the description, the inline code or the name", {
  expect_null(.describe_fn_sentence("Fitted with", NULL))
  expect_identical(
    .describe_fn_sentence("Fitted with", list(info = list(description = "A logistic fit"))),
    "Fitted with A logistic fit."
  )
  expect_identical(
    .describe_fn_sentence("Averaged with", list(source = "function (x) {\n  mean(x)\n}")),
    "Averaged with mean(x)."
  )
  expect_identical(
    .describe_fn_sentence("Fitted with", list(package = "pkg", name = "fit", version = "1.0")),
    "Fitted with pkg::fit (1.0)."
  )
  expect_error(.describe_fn_sentence(1, NULL))
})


test_that(".describe_provenance_step lists the settings of an unknown step", {
  expect_identical(
    .describe_provenance_step("custom", list(settings = list(k = 3L))),
    "Settings: k = 3L."
  )
  expect_error(.describe_provenance_step("custom", "not a list"))
})

# Names a dataset could carry that are also R code or knitr markup. Each one sets the
# `gdr_name_code_ran` option if any of it runs, which the tests below check for.
code_in_names <- c(
  braces = "Drug {{options(gdr_name_code_ran = TRUE)}}",
  inline = "Cell `r options(gdr_name_code_ran = TRUE)`",
  chunk = "Line\n```{r}\noptions(gdr_name_code_ran = TRUE)\n```",
  quote = "Quote\"]]; options(gdr_name_code_ran = TRUE); x[[\""
)
# The same names as they should appear in a markdown header: shown as written, with the
# newlines turned into spaces and the markdown and knitr syntax replaced by HTML entities.
code_in_names_md <- c(
  braces = "Drug &#123;&#123;options(gdr_name_code_ran = TRUE)&#125;&#125;",
  inline = "Cell &#96;r options(gdr_name_code_ran = TRUE)&#96;",
  chunk = "Line &#96;&#96;&#96;&#123;r&#125; options(gdr_name_code_ran = TRUE) &#96;&#96;&#96;",
  quote = "Quote&#34;&#93;&#93;; options(gdr_name_code_ran = TRUE); x&#91;&#91;&#34;"
)

knit_chunks <- function(chunks, envir) {
  withr::local_dir(withr::local_tempdir())
  # DT tables print as HTML widgets only when knitr knows the output is HTML
  pandoc_to <- knitr::opts_knit$get("rmarkdown.pandoc.to")
  knitr::opts_knit$set(rmarkdown.pandoc.to = "html")
  withr::defer(knitr::opts_knit$set(rmarkdown.pandoc.to = pandoc_to))
  knitr::knit(text = unlist(chunks), quiet = TRUE, envir = envir)
}

chunk_labels <- function(chunks) {
  lines <- unlist(strsplit(unlist(chunks), "\n", fixed = TRUE))
  sub("^```\\{r ([^,}]*).*$", "\\1", grep("^```\\{r", lines, value = TRUE))
}

test_that(".escape_md_text shows names as written in markdown", {
  expect_identical(.escape_md_text(unname(code_in_names)), unname(code_in_names_md))
  expect_identical(.escape_md_text("a&b <i>x</i>"), "a&#38;b &#60;i&#62;x&#60;/i&#62;")
  expect_identical(.escape_md_text("A-1 (B_2), c.3"), "A-1 (B_2), c.3")
  expect_identical(.escape_md_text("N,N'-bis \"x\""), "N,N&#39;-bis &#34;x&#34;")
  expect_identical(.escape_md_text(7L), "7")
})

test_that(".escape_html_attr keeps a value intact inside a double-quoted attribute", {
  expect_identical(.escape_html_attr("plots/a b.svg"), "plots/a b.svg")
  expect_identical(.escape_html_attr("p/`r x`\"<&'.svg"), "p/&#96;r x&#96;&#34;&#60;&#38;&#39;.svg")
  expect_identical(.escape_html_attr("a\nb\rc"), "a&#10;b&#13;c")
})

test_that("prep_plot_chunk does not run code from plot names", {
  options(gdr_name_code_ran = NULL)
  withr::defer(options(gdr_name_code_ran = NULL))
  flat <- as.list(sprintf("plot %d", seq_along(code_in_names)))
  names(flat) <- code_in_names
  nested <- list(flat, flat)
  names(nested) <- code_in_names[c("inline", "quote")]
  links <- lapply(code_in_names, function(nm) file.path("plots", paste0(nm, ".svg")))

  res_flat <- prep_plot_chunk(flat, "flat", link_list = links, dwn_list = links)
  res_nested <- prep_plot_chunk(nested, "nested")
  expect_null(getOption("gdr_name_code_ran"))

  expect_identical(chunk_labels(res_flat), sprintf("flat_%02d", seq_along(flat)))
  expect_identical(chunk_labels(res_nested),
                   sprintf("nested_%02d_%02d", rep(1:2, each = 4), rep(1:4, 2)))
  headers <- grep("^#", unlist(strsplit(unlist(res_flat), "\n", fixed = TRUE)), value = TRUE)
  expect_identical(headers, sprintf("### %s", unname(code_in_names_md)))
  expect_identical(vapply(res_nested, `[`, character(1), 1),
                   sprintf("### %s {.tabset .tabset-dropdown}\n\n", unname(code_in_names_md[c("inline", "quote")])))

  out <- knit_chunks(c(res_flat, res_nested), envir = list2env(list(flat = flat, nested = nested)))
  expect_null(getOption("gdr_name_code_ran"))
  expect_true(all(sprintf("## [1] \"plot %d\"", seq_along(flat)) %in% strsplit(out, "\n")[[1]]))
})

test_that("prep_plot_chunk passes saved plot paths to include_graphics as string literals", {
  options(gdr_name_code_ran = NULL)
  withr::defer(options(gdr_name_code_ran = NULL))
  dir <- withr::local_tempdir()
  path <- file.path(dir, "a\"); options(gdr_name_code_ran = TRUE); (\".svg")
  file.create(path)
  res <- prep_plot_chunk(list(p = "plot"), "saved", saved_plot_list = list(path))
  code <- grep("^knitr::include_graphics", strsplit(res[[1]], "\n", fixed = TRUE)[[1]], value = TRUE)
  exprs <- parse(text = code)
  expect_length(exprs, 1L)
  expect_identical(exprs[[1]][[2]], path)
  expect_true(grepl('out.width = "100%"}', res[[1]], fixed = TRUE))
  expect_null(getOption("gdr_name_code_ran"))
})

test_that("prep_nested_plot_chunk does not run code from plot names", {
  options(gdr_name_code_ran = NULL)
  withr::defer(options(gdr_name_code_ran = NULL))
  vis <- as.list(sprintf("plot %d", seq_along(code_in_names)))
  names(vis) <- code_in_names
  nested <- list(list(RV = vis))
  names(nested) <- code_in_names[["quote"]]
  nested <- list(nested)
  names(nested) <- code_in_names[["braces"]]

  res <- prep_nested_plot_chunk(nested, "nest")
  expect_null(getOption("gdr_name_code_ran"))

  expect_identical(chunk_labels(res), sprintf("nest__1_1_1_%d", seq_along(vis)))
  lines <- unlist(strsplit(unlist(res), "\n", fixed = TRUE))
  expect_true(sprintf("## %s {.tabset}", code_in_names_md[["braces"]]) %in% lines)
  expect_true(sprintf("### %s {.tabset .tabset-fade .tabset-pills}", code_in_names_md[["quote"]]) %in% lines)
  expect_true(all(sprintf("##### %s ", code_in_names_md) %in% lines))

  out <- knit_chunks(res, envir = list2env(list(nested = nested)))
  expect_null(getOption("gdr_name_code_ran"))
  expect_true(all(sprintf("## [1] \"plot %d\"", seq_along(vis)) %in% strsplit(out, "\n")[[1]]))
})

test_that("prep_double_table_chunk does not run code from table names", {
  options(gdr_name_code_ran = NULL)
  withr::defer(options(gdr_name_code_ran = NULL))
  metrics <- lapply(seq_along(code_in_names), function(i) data.table::data.table(value = i + 0.5))
  names(metrics) <- code_in_names
  tables <- list(metrics, metrics)
  names(tables) <- code_in_names[c("chunk", "quote")]

  res <- prep_double_table_chunk(tables, "tbl")
  expect_null(getOption("gdr_name_code_ran"))

  expect_identical(chunk_labels(res), sprintf("tbl_%d_%d", rep(1:2, each = 4), rep(1:4, 2)))
  lines <- unlist(strsplit(unlist(res), "\n", fixed = TRUE))
  expect_true(all(sprintf("### %s {.tabset .tabset-dropdown}", code_in_names_md[c("chunk", "quote")]) %in% lines))
  expect_true(all(sprintf("#### %s", code_in_names_md) %in% lines))

  out <- knit_chunks(res, envir = list2env(list(tables = tables), parent = environment(prep_double_table_chunk)))
  expect_null(getOption("gdr_name_code_ran"))
  expect_true(grepl("datatables", out, fixed = TRUE))
})

test_that("link helpers do not let a path break out of the link", {
  options(gdr_name_code_ran = NULL)
  withr::defer(options(gdr_name_code_ran = NULL))
  path <- "plots/`r options(gdr_name_code_ran = TRUE)`\" onclick=\"x.svg"
  zoom <- create_zoom_link(path)
  dwn <- create_download_link(path)
  expect_identical(zoom, sprintf("<a href=\"%s\" target=\"_blank\">\U1F50D Zoom In for Details</a>",
                                 .escape_html_attr(path)))
  expect_identical(dwn, sprintf("<a href=\"%s\" download>\U0001F4BE Download Table</a>",
                                .escape_html_attr(path)))
  knit_chunks(c(zoom, dwn), envir = new.env())
  expect_null(getOption("gdr_name_code_ran"))
})
