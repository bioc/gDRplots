context("Test common utils")

test_that("compute_distances works as expected", {
  # matrix without row names
  y <- matrix(LETTERS[1:9], nrow = 3, ncol = 3, dimnames = list(letters[1:3]))
  expect_error(compute_distances(y),
               "Assertion on 'x' failed: Must be of type 'numeric'")
  y <- matrix(seq_len(9), nrow = 3, ncol = 3)
  rownames(y) <- letters[seq_len(NROW(y))]
  expect_error(compute_distances(y, method = "str"),
               "Assertion on 'method' failed: Must be element of set")
  expect_error(compute_distances(y, use = "str"),
               "Assertion on 'use' failed: Must be element of set")
  expect_error(compute_distances(y, stand = "str"),
               "Assertion on 'stand' failed: Must be of type 'logical flag', not 'character'.")
  expect_error(compute_distances(y, dummy = "str"),
               "Assertion on 'dummy' failed: Must be of type 'number', not 'character'.")

  # all rows with variance
  x <- matrix(seq_len(9), nrow = 3, ncol = 3)
  rownames(x) <- letters[seq_len(NROW(x))]
  expect_equal(as.numeric(compute_distances(x)), rep(0, 3))
  expect_equal(as.numeric(compute_distances(x, stand = TRUE)), rep(1, 3))
  diag(x) <- NA
  expect_equal(as.numeric(compute_distances(x)), rep(0, 3))
  expect_equal(as.numeric(compute_distances(x, dummy = NA)), as.numeric(rep(NA, 3)))
  expect_equal(as.numeric(compute_distances(x, dummy = -Inf)), rep(-Inf, 3))

  xx <- matrix(-4:4, nrow = 3, ncol = 3)
  rownames(xx) <- letters[seq_len(NROW(xx))]
  expect_equal(as.numeric(compute_distances(xx)), rep(0, 3))
  expect_equal(as.numeric(compute_distances(xx, stand = TRUE)), rep(1, 3))
  expect_equal(as.numeric(compute_distances(xx, method = "manhattan")), c(3, 6, 3))

  # single row with no variance
  a <- t(matrix(c(rep(1, 3), withr::with_seed(1234, sample(seq_len(100), 15))), nrow = 3, ncol = 6))
  rownames(a) <- letters[seq_len(NROW(a))]
  expect_equal(sort(unique(as.numeric(compute_distances(a)))), seq(0, 2, 0.5))

  # single row with variance
  b <- t(matrix(c(rep(1, 15), withr::with_seed(1234, sample(seq_len(100), 3))), nrow = 3, ncol = 6))
  rownames(b) <- letters[seq_len(NROW(b))]
  expect_equal(as.numeric(compute_distances(b)), rep(1, 15))

  # single row with variance - small
  y <- matrix(c(1, 1, 2, 1), nrow = 2, ncol = 2)
  rownames(y) <- letters[seq_len(NROW(y))]
  expect_equal(as.numeric(compute_distances(y)), 1)

  # all rows with variance
  z <- matrix(withr::with_seed(1234, sample(seq_len(100), 9)), nrow = 3, ncol = 3)
  rownames(z) <- letters[seq_len(NROW(z))]
  expect_equal(as.numeric(compute_distances(z)), c(0.5, 1.5, 2.0))

  # all rows with no variance
  y <- matrix(1, nrow = 3, ncol = 3)
  rownames(y) <- letters[seq_len(NROW(y))]
  expect_equal(as.numeric(compute_distances(y)), rep(1, 3))
})

test_that("create_log_seq works as expected", {
  sequence <- c(1, 1.18920711500272, 1.4142135623731, 1.68179283050743, 2)

  # sequence is generated
  expect_equal(create_log_seq(1, 2, 5), sequence)
  # sequence has proper length
  expect_equal(length(create_log_seq(1, 2, 5)), 5)
  # sequence has proper limits
  expect_equal(create_log_seq(1, 2, 5)[1], 1)
  expect_equal(create_log_seq(1, 2, 5)[length(create_log_seq(1, 2, 5))], 2)
  # sequence grows linearly in log domain
  s <- create_log_seq(1, 2, 5)
  sLog <- log10(s)
  differences <- diff(sLog)
  differences <- signif(differences, 10)
  expect_true(length(unique(differences)) == 1L)

  expect_error(create_log_seq(NULL, 2, 5))
  expect_error(create_log_seq(-2, 2, 5))
  expect_error(create_log_seq(1, -5, 5))
  expect_error(create_log_seq(1, "str", 5))
  expect_error(create_log_seq(1, 2, TRUE))
  expect_error(create_log_seq(1, 2, 0))
})

test_that("round_to_unique_string works as expected", {
  vec <- c(0.00000000, 0.00000256, 0.00001280, 0.00006400, 0.00032000,
           0.00160000, 0.00800000, 0.04000000, 0.20000000, 1.00000000)

  res_1 <- round_to_unique_string(vec) # default
  expect_is(res_1, "character")
  expect_equal(res_1,
               c("0.000000", "0.000003", "0.000013", sprintf("%.4f", vec[4:NROW(vec)])))

  res_2 <- round_to_unique_string(num_vec = vec,
                                   initial_digits = 3)
  expect_is(res_2, "character")
  expect_equal(res_2,
               c("0.000000", "0.000003", "0.000013", "0.000064", "0.000320",
                 sprintf("%.3f", vec[6:NROW(vec)])))

  res_3 <- round_to_unique_string(num_vec = vec,
                                   initial_digits = max(nchar(format(vec, scientific = FALSE))))
  expect_is(res_3, "character")
  expect_equal(res_3, format(vec, scientific = FALSE, trim = FALSE))

  expect_error(round_to_unique_string(num_vec = as.character(vec)),
               "Assertion on 'num_vec' failed: Must be of type 'numeric'")
  expect_error(round_to_unique_string(num_vec = c(vec, NA)),
               "Assertion on 'num_vec' failed: Contains missing values")
  expect_error(round_to_unique_string(num_vec = vec,
                                       initial_digits = "4"),
               "Assertion on 'initial_digits' failed: Must be of type 'integerish'")
  expect_error(round_to_unique_string(num_vec = vec,
                                       initial_digits = 0),
               "Assertion on 'initial_digits' failed: Element 1 is not >= 1.")
})

test_that(".theme_bw builds the theme once and matches ggplot2::theme_bw", {
  th <- .theme_bw()
  expect_true(ggplot2::is_theme(th))
  expect_equal(th, ggplot2::theme_bw())
  testthat::local_mocked_bindings(theme_bw = function(...) stop("theme rebuilt"), .package = "ggplot2")
  expect_identical(.theme_bw(), th)
})

test_that(".warn_no_fit_source names the sources of a table that has none of the requested one", {
  dt <- data.table::data.table(
    normalization_type = c("RV", "RV", "GR", "GR", "GR"),
    fit_source = c("gDR", "alt", "gDR", "alt", "only_gr")
  )

  # one warning that names the requested source and the sources of the normalization type
  warns <- testthat::capture_warnings(.warn_no_fit_source(dt, "RV", "no_such_source"))
  expect_identical(
    warns,
    paste0("No rows with fit_source 'no_such_source' for normalization type 'RV'; ",
           "the fit sources of the data are: 'gDR', 'alt'"))
  expect_warning(.warn_no_fit_source(dt, "GR", "no_such_source"), "'gDR', 'alt', 'only_gr'")
  # a source of another normalization type does not count
  expect_warning(.warn_no_fit_source(dt, "RV", "only_gr"), "fit_source 'only_gr' for normalization type 'RV'")
  # the warning has no call, whatever calls the helper
  warn <- tryCatch(.warn_no_fit_source(dt, "RV", "no_such_source"), warning = function(w) w)
  expect_null(conditionCall(warn))

  # several normalization types, as in the PRISM entry points, give one message
  warns <- testthat::capture_warnings(.warn_no_fit_source(dt, c("GR", "RV"), "no_such_source"))
  expect_length(warns, 1L)
  expect_match(warns, "for normalization type 'GR, RV'; the fit sources of the data are: 'gDR', 'alt', 'only_gr'",
               fixed = TRUE)
  expect_silent(.warn_no_fit_source(dt, c("GR", "RV"), "only_gr"))

  # a missing fit source is shown as NA
  dt_na <- data.table::data.table(normalization_type = c("RV", "RV"), fit_source = c("gDR", NA))
  expect_warning(.warn_no_fit_source(dt_na, "RV", "no_such_source"), "are: 'gDR', NA$")

  # nothing to say: a source of the table, no source requested, no rows of the normalization type,
  # a table without the columns (such as the Averaged assay) and an empty table
  expect_silent(.warn_no_fit_source(dt, "RV", "alt"))
  expect_silent(.warn_no_fit_source(dt, "RV", NULL))
  expect_silent(.warn_no_fit_source(dt, "EI", "no_such_source"))
  expect_silent(.warn_no_fit_source(dt, character(0), "no_such_source"))
  expect_silent(.warn_no_fit_source(dt[, .(normalization_type)], "RV", "no_such_source"))
  expect_silent(.warn_no_fit_source(dt[, .(fit_source)], "RV", "no_such_source"))
  expect_silent(.warn_no_fit_source(dt[0], "RV", "no_such_source"))
  expect_null(.warn_no_fit_source(dt, "RV", "alt"))

  # the arguments are checked
  expect_error(.warn_no_fit_source(as.list(dt), "RV", "alt"), "Assertion on 'dt' failed")
  expect_error(.warn_no_fit_source(dt, NULL, "alt"), "Assertion on 'normalization_type' failed")
  expect_error(.warn_no_fit_source(dt, 1, "alt"), "Assertion on 'normalization_type' failed")
  expect_error(.warn_no_fit_source(dt, "RV", 1), "Assertion on 'fit_source' failed")
  expect_error(.warn_no_fit_source(dt, "RV", c("alt", "gDR")), "Assertion on 'fit_source' failed")
})
