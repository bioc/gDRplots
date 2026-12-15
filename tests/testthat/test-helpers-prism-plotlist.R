context("Test helpers-prism-plotlist")

test_that(".create_PRISM_plot_list works as expected", {
  meta_data_path <- system.file("testdata/Model.csv", package = "gDRplots")
  metadata_columns <- c("OncotreeLineage", "Sex", "PatientRace")
  feat_data_path <- system.file("testdata", package = "gDRplots")
  feature_sets <- c("CRISPRGeneEffect", "OmicsSomaticMutationsMatrixHotspot")

  # scenario: creat PRISM plot for single-agent data
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics_sa <- gDRutils::convert_se_assay_to_dt(se = se,
                                                    assay_name = "Metrics")
  dt_average <- gDRutils::convert_se_assay_to_dt(se = se,
                                                 assay_name = "Averaged")
  d_names_sa <- c("drug_021", "drug_026")

  res_1 <- .create_PRISM_plot_list(experiment_type = "sa",
                                    dt_metrics_sa = dt_metrics_sa,
                                    drug1_name_vec = d_names_sa,
                                    meta_data_path = meta_data_path,
                                    feat_data_path = feat_data_path,
                                    feature_sets = feature_sets) # default

  res_1_w <- create_PRISM_plot_list_sa(drug_name_vec = d_names_sa,
                                        dt_metrics = dt_metrics_sa,
                                        meta_data_path = meta_data_path,
                                        feat_data_path = feat_data_path,
                                        feature_sets = feature_sets) # default

  expect_equivalent(names(unlist(res_1)), names(unlist(res_1_w)))
  expect_is(res_1, "list")
  expect_is(res_1_w, "list")
  expect_length(res_1, NROW(c("ls_plot", "ls_assoc_data")))
  expect_length(res_1_w, NROW(c("ls_plot", "ls_assoc_data")))
  expect_equal(unique(vapply(seq_len(NROW(res_1)), function(nm) NROW(res_1[[nm]]), numeric(1))),
               NROW(feature_sets))
  expect_equal(unique(vapply(seq_len(NROW(res_1_w)), function(nm) NROW(res_1_w[[nm]]), numeric(1))),
               NROW(feature_sets))
  expect_length(res_1[[1]][[1]], NROW(d_names_sa))
  expect_length(res_1_w[[1]][[1]], NROW(d_names_sa))
  expect_length(res_1[[1]][[1]][[1]], 1) # only RV
  expect_length(res_1_w[[1]][[1]][[1]], 1) # only RV
  expect_length(res_1[[1]][[1]][[1]][[1]], NROW(c("xc50", "x_mean", "x_max"))) # metrics
  expect_length(res_1_w[[1]][[1]][[1]][[1]], NROW(c("xc50", "x_mean", "x_max"))) # metrics

  # scenario: creat PRISM plot for combo data
  mae <- gDRutils::get_synthetic_data("combo_matrix_small")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_metrics_combo <- gDRutils::convert_se_assay_to_dt(se = se,
                                                       assay_name = "Metrics")
  dt_scores <- gDRutils::convert_se_assay_to_dt(se = se,
                                                assay_name = "scores")
  d_names <- c("drug_004", "drug_005")
  d_names_2 <- "drug_021"

  res_2 <- .create_PRISM_plot_list(experiment_type = "combo",
                                   dt_metrics_sa = NULL,
                                   dt_metrics_combo = dt_metrics_combo,
                                   drug1_name_vec = d_names,
                                   drug2_name_vec = d_names_2,
                                   meta_data_path = meta_data_path,
                                   feat_data_path = feat_data_path,
                                   feature_sets = feature_sets)

  res_2_w <- create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                          drug2_name_vec = d_names_2,
                                          dt_metrics = dt_metrics_combo,
                                          meta_data_path = meta_data_path,
                                          feat_data_path = feat_data_path,
                                          feature_sets = feature_sets) # default

  expect_equivalent(names(unlist(res_2)), names(unlist(res_2_w)))
  expect_is(res_2, "list")
  expect_is(res_2_w, "list")
  expect_length(res_2, NROW(c("ls_plot", "ls_assoc_data")))
  expect_length(res_2_w, NROW(c("ls_plot", "ls_assoc_data")))
  expect_equal(unique(vapply(seq_len(NROW(res_2)), function(nm) NROW(res_2[[nm]]), numeric(1))),
               NROW(feature_sets))
  expect_equal(unique(vapply(seq_len(NROW(res_2_w)), function(nm) NROW(res_2_w[[nm]]), numeric(1))),
               NROW(feature_sets))

  expect_length(res_2[[1]][[1]], NROW(expand.grid(d_names, d_names_2, stringsAsFactors = FALSE)))
  expect_length(res_2_w[[1]][[1]], NROW(expand.grid(d_names, d_names_2, stringsAsFactors = FALSE)))
  expect_length(res_2[[1]][[1]][[1]], 1) # only RV
  expect_length(res_2_w[[1]][[1]][[1]], 1) # only RV
  expect_true(all(vapply(c("xc50", "x_mean", "x_max"), function(met) {
    any(grepl(met, names(res_2[[1]][[1]][[1]][[1]]))) }, FUN.VALUE = logical(1)))) # metrics
  expect_true(all(vapply(c("xc50", "x_mean", "x_max"), function(met) {
    any(grepl(met, names(res_2_w[[1]][[1]][[1]][[1]]))) }, FUN.VALUE = logical(1)))) # metrics

  # scenario: DrugName column is a factor and drug1_name_vec defaults to available_drugs (sa)
  dt_metrics_sa_factor <- data.table::copy(dt_metrics_sa)
  dt_metrics_sa_factor[["DrugName"]] <- factor(dt_metrics_sa_factor[["DrugName"]])
  dt_average_factor <- data.table::copy(dt_average)
  dt_average_factor[["DrugName"]] <- factor(dt_average_factor[["DrugName"]])
  res_1_factor <- .create_PRISM_plot_list(experiment_type = "sa",
                                           dt_metrics_sa = dt_metrics_sa_factor,
                                           dt_average = dt_average_factor,
                                           drug1_name_vec = NULL,
                                           meta_data_path = meta_data_path,
                                           feat_data_path = feat_data_path,
                                           feature_sets = feature_sets)
  expect_is(res_1_factor, "list")
  expect_length(res_1_factor, NROW(c("ls_plot", "ls_assoc_data")))

  # scenario: DrugName/DrugName_2 columns are factors (combo)
  dt_metrics_combo_factor <- data.table::copy(dt_metrics_combo)
  dt_metrics_combo_factor[["DrugName"]] <- factor(dt_metrics_combo_factor[["DrugName"]])
  dt_metrics_combo_factor[["DrugName_2"]] <- factor(dt_metrics_combo_factor[["DrugName_2"]])
  res_2_factor <- .create_PRISM_plot_list(experiment_type = "combo",
                                          dt_metrics_sa = NULL,
                                          dt_metrics_combo = dt_metrics_combo_factor,
                                          drug1_name_vec = d_names,
                                          drug2_name_vec = d_names_2,
                                          meta_data_path = meta_data_path,
                                          feat_data_path = feat_data_path,
                                          feature_sets = feature_sets)
  expect_is(res_2_factor, "list")
  expect_length(res_2_factor, NROW(c("ls_plot", "ls_assoc_data")))

  # testing assertions
  expect_error(.create_PRISM_plot_list(experiment_type = "str",
                                       dt_metrics_sa = dt_metrics_sa,
                                       drug1_name_vec = d_names_sa,
                                       meta_data_path = meta_data_path,
                                       feat_data_path = feat_data_path,
                                       feature_sets = feature_sets),
               "Assertion on 'experiment_type' failed: Must be element of set")
})

test_that("create_PRISM_plot_list_sa works as expected", {
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se = se,
                                                 assay_name = "Metrics")
  dt_average <- gDRutils::convert_se_assay_to_dt(se = se,
                                                 assay_name = "Averaged")
  d_names <- c("drug_021", "drug_026")

  meta_data_path <- system.file("testdata/Model.csv", package = "gDRplots")
  metadata_columns <- c("OncotreeLineage", "Sex", "PatientRace")
  feat_data_path <- system.file("testdata", package = "gDRplots")
  feature_sets <- c("CRISPRGeneEffect", "OmicsSomaticMutationsMatrixHotspot")

  res_1 <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                     dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     meta_data_path = meta_data_path,
                                     feat_data_path = feat_data_path,
                                     feature_sets = feature_sets)
  expect_is(res_1, "list")
  expect_length(res_1, NROW(c("ls_plot", "ls_assoc_data")))
  expect_equal(unique(vapply(seq_len(NROW(res_1)), function(nm) NROW(res_1[[nm]]), numeric(1))),
               NROW(feature_sets))
  expect_length(res_1[[1]][[1]], NROW(d_names))
  expect_length(res_1[[1]][[1]][[1]], 1) # only RV
  expect_length(res_1[[1]][[1]][[1]][[1]],
                NROW(c("xc50", "x_mean", "x_max")) + NROW(unique(dt_average$Concentration))) # metrics
  expect_equal(unique(vapply(seq_len(NROW(c("ls_plot", "ls_assoc_data"))),
                             function(nm) NROW(res_1[[nm]][[1]][[1]][["RV"]]), numeric(1))),
               NROW(c("xc50", "x_mean", "x_max")) + NROW(unique(dt_average$Concentration)))

  # scenario: check decoding of OmicsSomaticMutationsMatrixHotspot
  res_1_decode <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                            dt_metrics = dt_metrics,
                                            dt_average = dt_average,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets,
                                            with_decoding = TRUE)
  expect_is(res_1_decode, "list")
  expect_length(res_1_decode, NROW(c("ls_plot", "ls_assoc_data")))

  .select <- function(ls_, drug_) {
    ls_[["ls_assoc_data"]][["OmicsSomaticMutationsMatrixHotspot"]][[drug_]][["RV"]]
  }
  expect_false(all(
    vapply(seq_along(.select(res_1_decode, d_names[1])), function(i) {
      if (!is.null(.select(res_1_decode, d_names[1])[[i]])) {
        identical(.select(res_1_decode, d_names[1])[[i]], .select(res_1, d_names[1])[[i]])
      } else {
        FALSE # for xc50 is NULL
      }
    }, logical(1))))

  # scenario: only dt_metrics and not available feature
  res_2 <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                     dt_metrics = dt_metrics,
                                     dt_average = NULL,
                                     metric = "x_mean",
                                     normalization_type_vec = c("RV", "GR"),
                                     meta_data_path = meta_data_path,
                                     feat_data_path = feat_data_path,
                                     feature_sets = c(feature_sets, "non_available_feature"))
  expect_is(res_2, "list")
  expect_length(res_2, NROW(c("ls_plot", "ls_assoc_data")))
  expect_equal(names(res_2), c("ls_plot", "ls_assoc_data"))
  expect_equal(unique(vapply(seq_len(NROW(res_2)), function(nm) NROW(res_2[[nm]]), numeric(1))),
               NROW(feature_sets))
  expect_equal(names(res_2[[1]]), feature_sets)
  expect_equal(names(res_2[[1]][[1]]), d_names)
  expect_equal(names(res_2[[1]][[1]][[1]]), c("RV", "GR"))
  expect_length(res_2[[1]][[1]][[1]][["RV"]], NROW(c("x_mean")))
  expect_length(res_2[[2]][[1]][[1]][["RV"]], NROW(c("x_mean")))
  expect_is(res_2[["ls_plot"]][[1]][[1]][["RV"]][[1]], "ggplot")
  expect_is(res_2[["ls_assoc_data"]][[1]][[1]][["RV"]][[1]], "data.table")

  # scenario: check default dt_average
  res_2_bis <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         metric = "x_mean",
                                         normalization_type_vec = c("RV", "GR"),
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = c(feature_sets, "non_available_feature"))
  expect_equivalent(names(unlist(res_2)), names(unlist(res_2_bis)))

  # scenario: all meta columns and features
  res_3 <- create_PRISM_plot_list_sa(drug_name_vec = c(d_names, "non_available_drug"),
                                     dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     normalization_type_vec = "GR",
                                     meta_data_path = meta_data_path,
                                     feat_data_path = feat_data_path,
                                     feature_sets = feature_sets[1],
                                     metadata_columns = metadata_columns)
  expect_is(res_3, "list")
  expect_length(res_3, NROW(c("ls_plot", "ls_assoc_data")))
  expect_length(res_3[[1]], NROW(feature_sets[1]) + NROW(metadata_columns))
  expect_equal(names(res_3[[1]]), c(feature_sets[1], metadata_columns))
  expect_length(res_3[["ls_plot"]][[1]], NROW(d_names))
  expect_length(res_3[["ls_assoc_data"]][[1]], NROW(d_names))
  expect_equal(names(res_3[[1]][[1]]), d_names)
  expect_equal(names(res_3[[1]][[1]][[1]]), "GR") # only GR
  expect_length(res_3[["ls_plot"]][[1]][[1]][[1]],
                NROW(c("xc50", "x_mean", "x_max")) + NROW(unique(dt_average$Concentration))) # metrics
  expect_length(res_3[["ls_assoc_data"]][[1]][[1]][[1]],
                NROW(c("xc50", "x_mean", "x_max")) + NROW(unique(dt_average$Concentration))) # metrics

  # scenario: only dt_average and not available meta
  res_4 <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                     dt_metrics = NULL,
                                     dt_average = dt_average,
                                     normalization_type_vec = c("RV", "GR"),
                                     meta_data_path = meta_data_path,
                                     feat_data_path = NULL,
                                     feature_sets = feature_sets,
                                     metadata_columns = c(metadata_columns[1], "non_available_meta"))
  expect_is(res_4, "list")
  expect_length(res_4, NROW(c("ls_plot", "ls_assoc_data")))
  expect_length(res_4[["ls_plot"]], NROW(metadata_columns[1]))
  expect_length(res_4[["ls_assoc_data"]], NROW(metadata_columns[1]))
  expect_equal(names(res_4[[1]]), metadata_columns[1])
  expect_equal(names(res_4[[2]]), metadata_columns[1])
  expect_length(res_4[[1]][[1]], NROW(d_names))
  expect_equal(names(res_4[[1]][[1]][[1]]), c("RV", "GR"))
  expect_length(res_4[["ls_plot"]][[1]][[1]][[1]],
                NROW(unique(dt_average$Concentration))) # metrics
  expect_length(res_4[["ls_assoc_data"]][[1]][[1]][[1]],
                NROW(unique(dt_average$Concentration))) # metrics

  # scenario: no data for given drugs
  dt_metrics_GR <- data.table::copy(dt_metrics)[normalization_type == "GR", ]
  expect_message({
    res_5 <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                       dt_metrics = dt_metrics_GR,
                                       dt_average = dt_average,
                                       meta_data_path = meta_data_path,
                                       feat_data_path = feat_data_path,
                                       feature_sets = feature_sets)
  }, "There was no data for selected drugs.")
  expect_length(res_5, 0)

  expect_error(create_PRISM_plot_list_sa(drug_name_vec = 1:3,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets[1]),
               "Assertion on 'drug1_name_vec' failed: Must be of type 'character'")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = unlist(dt_metrics),
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets),
               "Assertion on 'dt_metrics_sa' failed: Must be a data.table")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = unlist(dt_average),
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets[1]),
               "Assertion on 'dt_average' failed: Must be a data.table")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = NULL,
                                         dt_average = NULL,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets[1]),
               "Provide response data - at least one of `dt_metrics` or `dt_average`.")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         metric = NULL,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets[1]),
               "Assertion on 'metric' failed: Must be a subset of")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         metric = "not_known_metric",
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets[1]),
               "Assertion on 'metric' failed: Must be a subset of")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = 1:3,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets[1]),
               "Assertion on 'meta_data_path' failed: Must be of type 'string'")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = "path/meta_data.qs2",
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets),
               "Assertion on 'File extension must be exactly '.csv' or '.csv.gz'")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = 1,
                                         feature_sets = feature_sets[1]),
               "Assertion on 'feat_data_path' failed: Must be of type 'string'")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = "path/that/not_exist",
                                         feature_sets = feature_sets[1]),
               "Assertion on 'feat_data_path' failed: Directory 'path/that/not_exist' does not exist")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = 1:2),
               "Assertion on 'feature_sets' failed: Must be of type 'character'")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = NULL),
               "Provide consistent values for `feature_sets` and `feat_data_path` for DepMap subset.")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = NULL,
                                         feature_sets = NULL,
                                         metadata_columns = NULL),
               "Provide `feature_sets` or `metadata_columns` for DepMap subset.")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = NULL,
                                         metadata_columns = 1:3),
               "Assertion on 'metadata_columns' failed: Must be of type 'character'")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = NULL,
                                         feature_sets = feature_sets,
                                         metadata_columns = NULL),
               "Provide consistent values for `feature_sets` and `feat_data_path` for DepMap subset.")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets,
                                         clear_taxonomy_info = "str"),
               "Assertion on 'clear_taxonomy_info' failed: Must be of type 'logical flag'")
  expect_error(create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                         dt_metrics = dt_metrics,
                                         dt_average = dt_average,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets,
                                         with_decoding = 1),
               "Assertion on 'with_decoding' failed: Must be of type 'logical flag'")
})

test_that("create_PRISM_plot_list_combo works as expected", {
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se = se,
                                                 assay_name = "Metrics")
  dt_scores <- gDRutils::convert_se_assay_to_dt(se = se,
                                                assay_name = "scores")
  d_names <- "drug_011"
  d_names_2 <- "drug_021"
  # drug 2 without effect along its own dilution: its xc50 values are infinite, so the association
  # data of its series are empty
  dt_metrics[DrugName == d_names & DrugName_2 == d_names_2 & dilution_drug == "drug_2", xc50 := Inf]

  meta_data_path <- system.file("testdata/Model.csv", package = "gDRplots")
  metadata_columns <- c("OncotreeLineage", "PatientRace")
  feat_data_path <- system.file("testdata", package = "gDRplots")
  feature_sets <- c("CRISPRGeneEffect", "OmicsArmLevelCNA")

  res_1 <- create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                        drug2_name_vec = d_names_2,
                                        dt_metrics = dt_metrics,
                                        dt_scores = dt_scores,
                                        meta_data_path = meta_data_path,
                                        feat_data_path = feat_data_path,
                                        feature_sets = feature_sets) # default
  expect_is(res_1, "list")
  expect_length(res_1, NROW(c("ls_plot", "ls_assoc_data")))
  expect_equal(unique(vapply(seq_len(NROW(res_1)), function(nm) NROW(res_1[[nm]]), numeric(1))),
               NROW(feature_sets))
  expect_length(res_1[["ls_plot"]][[1]],
                NROW(expand.grid(d_names, d_names_2, stringsAsFactors = FALSE)))
  expect_length(res_1[["ls_assoc_data"]][[1]],
                NROW(expand.grid(d_names, d_names_2, stringsAsFactors = FALSE)))
  expect_length(res_1[[1]][[1]][[1]], 1) # only RV
  expect_true(all(vapply(c("xc50", "x_mean", "x_max", "hsa_score", "bliss_score"), function(met) {
    any(grepl(met, names(res_1[["ls_plot"]][[1]][[1]][[1]])))
  }, FUN.VALUE = logical(1)))) # metrics
  expect_true(all(vapply(c("xc50", "x_mean", "x_max", "hsa_score", "bliss_score"), function(met) {
    any(grepl(met, names(res_1[["ls_assoc_data"]][[1]][[1]][[1]])))
  }, FUN.VALUE = logical(1))))

  # scenario: check decoding of OmicsArmLevelCNA
  # the series of the pair are infinite in some cell lines, so some correlations cannot be
  # computed on the few cell lines left and WGCNA warns about it
  plot_list_quietly <- function(...) purrr::quietly(create_PRISM_plot_list_combo)(...)$result
  res_1_decode <- plot_list_quietly(drug1_name_vec = d_names,
                                    drug2_name_vec = d_names_2,
                                    dt_metrics = dt_metrics,
                                    dt_scores = dt_scores,
                                    meta_data_path = meta_data_path,
                                    feat_data_path = feat_data_path,
                                    feature_sets = feature_sets,
                                    with_decoding = TRUE)
  expect_is(res_1_decode, "list")
  expect_length(res_1_decode, NROW(c("ls_plot", "ls_assoc_data")))

  expect_false(any(
    vapply(seq_along(res_1_decode[["ls_assoc_data"]][["OmicsArmLevelCNA"]][[1]][["RV"]]), function(i) {
      if (!is.null(res_1_decode[["ls_assoc_data"]][["OmicsArmLevelCNA"]][[1]][["RV"]][[i]])) {
        identical(res_1_decode[["ls_assoc_data"]][["OmicsArmLevelCNA"]][[1]][["RV"]][[i]],
                  res_1[["ls_assoc_data"]][["OmicsArmLevelCNA"]][[1]][["RV"]][[i]])
      } else {
        FALSE # for xc50 is NULL
      }
    }, logical(1))))

  # scenario: only dt_metrics and not available feature
  res_2 <- plot_list_quietly(drug1_name_vec = d_names,
                             drug2_name_vec = d_names_2,
                             dt_metrics = dt_metrics,
                             dt_scores = NULL,
                             normalization_type_vec = c("RV", "GR"),
                             meta_data_path = meta_data_path,
                             feat_data_path = feat_data_path,
                             feature_sets = c(feature_sets[2], "non_available_feature"))
  expect_is(res_2, "list")
  expect_length(res_2, NROW(c("ls_plot", "ls_assoc_data")))
  expect_equal(names(res_2), c("ls_plot", "ls_assoc_data"))
  expect_equal(unique(vapply(seq_len(NROW(res_2)), function(nm) NROW(res_2[[nm]]), numeric(1))),
               NROW(feature_sets[2]))
  expect_equal(names(res_2[[1]]), feature_sets[2])
  expect_length(names(res_2[[1]][[1]]),
                NROW(expand.grid(d_names, d_names_2, stringsAsFactors = FALSE)))
  expect_equal(names(res_2[[1]][[1]][[1]]), c("RV", "GR"))
  expect_false(all(vapply(c("hsa_score", "bliss_score"), function(met) {
    any(grepl(met, names(res_2[["ls_plot"]][[1]][[1]][[1]])))
  }, FUN.VALUE = logical(1)))) # dt_scores = NULL nolint
  expect_false(all(vapply(c("hsa_score", "bliss_score"), function(met) {
    any(grepl(met, names(res_2[["ls_assoc_data"]][[1]][[1]][[1]])))
  }, FUN.VALUE = logical(1))))
  expect_is(res_2[["ls_plot"]][[1]][[1]][["RV"]][[2]], "ggplot")
  expect_null(res_2[["ls_assoc_data"]][[1]][[1]][["RV"]][[2]]) # empty plot

  res_2_bis <- plot_list_quietly(drug1_name_vec = d_names,
                                 drug2_name_vec = d_names_2,
                                 dt_metrics = dt_metrics,
                                 normalization_type_vec = c("RV", "GR"),
                                 meta_data_path = meta_data_path,
                                 feat_data_path = feat_data_path,
                                 feature_sets = c(feature_sets[2], "non_available_feature"))
  expect_equivalent(names(unlist(res_2)), names(unlist(res_2_bis)))

  # scenario: all meta columns and features
  res_3 <- create_PRISM_plot_list_combo(drug1_name_vec = c(d_names, "non_available_drug"),
                                        drug2_name_vec = d_names_2,
                                        dt_metrics = dt_metrics,
                                        dt_scores = NULL,
                                        normalization_type_vec = "GR",
                                        metric = "x_max",
                                        meta_data_path = meta_data_path,
                                        feat_data_path = feat_data_path,
                                        feature_sets = feature_sets[1],
                                        metadata_columns = metadata_columns)
  expect_is(res_3, "list")
  expect_length(res_3, NROW(c("ls_plot", "ls_assoc_data")))
  expect_length(res_3[[1]], NROW(feature_sets[1]) + NROW(metadata_columns))
  expect_equal(names(res_3[[1]]), c(feature_sets[1], metadata_columns))
  expect_length(res_3[["ls_plot"]][[1]], NROW(d_names))
  expect_length(res_3[["ls_assoc_data"]][[1]], NROW(d_names))
  expect_length(names(res_3[[1]][[1]]),
                NROW(expand.grid(d_names, d_names_2, stringsAsFactors = FALSE)))
  expect_equal(names(res_3[[1]][[1]][[1]]), "GR") # only GR
  expect_true(all(grepl("GR_gDR_x_max",
                        names(res_3[["ls_plot"]][[1]][[1]][[1]])))) # metrics
  expect_true(all(grepl("GR_gDR_x_max",
                        names(res_3[["ls_assoc_data"]][[1]][[1]][[1]])))) # metrics

  # scenario: only dt_average and not available meta
  res_4 <- create_PRISM_plot_list_combo(drug1_name_vec = d_names[1],
                                        drug2_name_vec = d_names_2,
                                        dt_metrics = NULL,
                                        dt_scores = dt_scores,
                                        metric_scores = "hsa_score",
                                        normalization_type_vec = "GR",
                                        meta_data_path = meta_data_path,
                                        feat_data_path = feat_data_path,
                                        feature_sets = "non_available_feat",
                                        metadata_columns = c(metadata_columns[1], "non_available_meta"))
  expect_is(res_4, "list")
  expect_length(res_4, NROW(c("ls_plot", "ls_assoc_data")))
  expect_length(res_4[["ls_plot"]], NROW(metadata_columns[1]))
  expect_length(res_4[["ls_assoc_data"]], NROW(metadata_columns[1]))
  expect_equal(names(res_4[[1]]), metadata_columns[1])
  expect_equal(names(res_4[[2]]), metadata_columns[1])
  expect_equal(names(res_4[[1]][[1]]), sprintf("%s x %s", d_names[1], d_names_2))
  expect_equal(names(res_4[["ls_plot"]][[1]][[1]]), "GR")
  expect_equal(names(res_4[["ls_assoc_data"]][[1]][[1]]), "GR")
  expect_true(all(grepl("GR_gDR_hsa_score",
                        names(res_4[["ls_plot"]][[1]][[1]][[1]])))) # metrics
  expect_true(all(grepl("GR_gDR_hsa_score",
                        names(res_4[["ls_assoc_data"]][[1]][[1]][[1]])))) # metrics

  # scenario: no data for given drugs
  dt_metrics_GR <- data.table::copy(dt_metrics)[normalization_type == "GR", ]
  expect_message({
    res_5 <- create_PRISM_plot_list_combo(drug1_name_vec = d_names[1],
                                          drug2_name_vec = d_names_2,
                                          dt_metrics = dt_metrics_GR,
                                          dt_scores = dt_scores,
                                          normalization_type_vec = "RV",
                                          metric = "xc50",
                                          metric_scores = "hsa_score",
                                          meta_data_path = meta_data_path,
                                          feat_data_path = feat_data_path,
                                          feature_sets = feature_sets,
                                          metadata_columns = "non_available_meta")
  }, "There was no data for selected drugs combination.")
  expect_length(res_5, 0)

  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = 1:3,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Assertion on 'drug1_name_vec' failed: Must be of type 'character'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = c(NA, NA),
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Assertion on 'drug2_name_vec' failed: Contains only missing values")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = data.table::data.table(),
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Assertion on 'dt_metrics_combo' failed: Must have at least 1 rows")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = unlist(dt_scores),
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Assertion on 'dt_scores' failed: Must be a data.table")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = NULL,
                                            dt_scores = NULL,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Provide response data - at least one of `dt_metrics` or `dt_scores`.")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = NULL,
                                            metric = NULL,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Assertion on 'metric' failed: Must be a subset of")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = 1:3,
                                            feature_sets = feature_sets),
               "Assertion on 'meta_data_path' failed: Must be of type 'string'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = "path/meta_data.qs2",
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Assertion on 'File extension must be exactly '.csv' or '.csv.gz'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = 1,
                                            feature_sets = feature_sets[1]),
               "Assertion on 'feat_data_path' failed: Must be of type 'string'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = "path/that/not_exist",
                                            feature_sets = feature_sets[1]),
               "Assertion on 'feat_data_path' failed: Directory 'path/that/not_exist' does not exist")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = 1:2),
               "Assertion on 'feature_sets' failed: Must be of type 'character'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = NULL),
               "Provide consistent values for `feature_sets` and `feat_data_path` for DepMap subset.")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = NULL,
                                            feature_sets = NULL,
                                            metadata_columns = NULL),
               "Provide `feature_sets` or `metadata_columns` for DepMap subset.")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = NULL,
                                            metadata_columns = 1:3),
               "Assertion on 'metadata_columns' failed: Must be of type 'character'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = NULL,
                                            feature_sets = feature_sets,
                                            metadata_columns = NULL),
               "Provide consistent values for `feature_sets` and `feat_data_path` for DepMap subset.")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets,
                                            clear_taxonomy_info = NULL),
               "Assertion on 'clear_taxonomy_info' failed: Must be of type 'logical flag'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = d_names,
                                            drug2_name_vec = d_names_2,
                                            dt_metrics = dt_metrics,
                                            dt_scores = dt_scores,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets,
                                            with_decoding = list()),
               "Assertion on 'with_decoding' failed: Must be of type 'logical flag'")
})


test_that("create_PRISM_summary_list works as expected", {
  d_path <- system.file("testdata", package = "gDRplots")
  ls_RV <- list.files(d_path, pattern = "tab_assoc_RV")
  ls_GR <- list.files(d_path, pattern = "tab_assoc_GR")
  assoc_sum_RV <- prep_assoc_summary(dir_path = d_path, ls_file = ls_RV)
  assoc_sum_GR <- prep_assoc_summary(dir_path = d_path, ls_file = ls_GR)

  res_1 <- create_PRISM_summary_list(assoc_summary_RV = assoc_sum_RV) # default
  expect_is(res_1, "list")
  expect_length(res_1, 2)
  expect_true(all(names(res_1) %in% c("drug_001", "drug_002")))
  expect_true(all(vapply(seq_len(NROW(res_1)), function(i) names(res_1[[i]]) == "RV", logical(1))))
  expect_true(all(vapply(seq_len(NROW(res_1)), function(i) {
    all(res_1[[i]][["RV"]][, .N, by = c("feat_meta", "feature", "response")]$N == 1)
  }, logical(1)))) # unique combinations
  expect_true(all(vapply(seq_len(NROW(res_1)), function(i) {
    all(res_1[[i]][["RV"]]$q_value < 0.05)
  }, logical(1)))) # default alpha

  res_2 <- create_PRISM_summary_list(assoc_summary_RV = assoc_sum_RV,
                                     assoc_summary_GR = assoc_sum_GR)
  expect_is(res_2, "list")
  expect_length(res_2, 3)
  expect_true(all(names(res_2) %in% c("drug_001", "drug_002", "drug_003")))
  expect_true(all(vapply(seq_len(NROW(res_1)), function(i) {
    all(data.table::rbindlist(res_1[[i]])[, .N, by = c("feat_meta", "feature", "response")]$N == 1)
  }, logical(1)))) # unique combinations
  expect_true(all(vapply(seq_len(NROW(res_2)), function(i) {
    all(data.table::rbindlist(res_2[[i]])$q_value < 0.05)
  }, logical(1)))) # default alpha

  # scenario: creat summary for empty list
  assoc_sum_RV_small <- prep_assoc_summary(dir_path = d_path,
                                           ls_file = ls_RV,
                                           alpha = 0.001)
  res_3 <- create_PRISM_summary_list(assoc_summary_RV = assoc_sum_RV_small)
  expect_is(res_3, "list")
  expect_length(res_3, 0)

  expect_error(create_PRISM_summary_list(assoc_summary_RV = as.list(assoc_sum_RV)),
               "Assertion on 'assoc_summary_RV' failed: Must be a data.table")
  expect_error(create_PRISM_summary_list(assoc_summary_RV = assoc_sum_RV,
                                         assoc_summary_GR = as.list(assoc_sum_GR)),
               "Assertion on 'assoc_summary_GR' failed: Must be a data.table")
  expect_error(create_PRISM_summary_list(assoc_summary_RV = assoc_sum_RV[, 1:3]),
               "failed: Names must include the elements")
  expect_error(create_PRISM_summary_list(assoc_summary_RV = assoc_sum_RV,
                                         assoc_summary_GR = assoc_sum_GR[, 1:3]),
               "failed: Names must include the elements")
})


test_that(".get_info_from_name works as expected", {
  f_n <- "name_chunk__FEAT_DRUG_ABC_RV_gDR_log10_xc50.xlsx"
  res_1 <- .get_info_from_name(f_n)
  expect_is(res_1, "list")
  expect_length(res_1, 2)
  expect_equal(res_1, list(drug_grid = "DRUG_ABC", feat_meta = "FEAT"))

  f_n_2 <- "NAME_SECTION__MetaForData_drugVIP_001_GR_AUC"
  res_2 <- .get_info_from_name(f_n_2,
                               normalization_type = "GR")
  expect_is(res_2, "list")
  expect_length(res_2, 2)
  expect_equal(res_2, list(drug_grid = "drugVIP_001", feat_meta = "MetaForData"))

  expect_error(.get_info_from_name(file_name = "name_META_drug_001_RV_AUC",
                                   normalization_type = "GR"),
               "Assertion on 'file_name' failed: Must comply to pattern")
  expect_error(.get_info_from_name("name_META_drug_001_RV_AUC"),
               "Assertion on 'file_name' failed: Must comply to pattern")
  expect_error(.get_info_from_name(f_n,
                                   normalization_type = "XX"),
               "Assertion on 'normalization_type' failed: Must be element of set")
})

test_that(".get_info_from_names works as expected", {
  f_n <- "plt__FEAT_DRUG_ABC_RV_AUC"
  res <- .get_info_from_names(f_n, normalization_type = "RV")
  expect_is(res, "list")
  expect_length(res, 2)
  expect_equal(res, list(drug_grid = "DRUG_ABC", feat_meta = "FEAT"))

  expect_error(.get_info_from_names(123),
               "Assertion on 'file_names' failed")
  expect_error(.get_info_from_names(f_n, normalization_type = "XX"),
               "Assertion on 'normalization_type' failed")
})

test_that("the PRISM entry points warn once about a fit source without rows", {
  meta_data_path <- system.file("testdata/Model.csv", package = "gDRplots")
  feat_data_path <- system.file("testdata", package = "gDRplots")
  feature_sets <- "CRISPRGeneEffect"
  msg <- "fit_source 'no_such_source' for normalization type 'RV'; the fit sources of the data are: 'gDR'"

  # single-agent data: the Averaged assay has no fit source column, so the Metrics table gives the warning
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("sa")]]
  dt_metrics <- gDRutils::convert_se_assay_to_dt(se = se, assay_name = "Metrics")
  dt_average <- gDRutils::convert_se_assay_to_dt(se = se, assay_name = "Averaged")
  d_names <- c("drug_021", "drug_026")
  warns <- testthat::capture_warnings(
    expect_message(
      res <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                       dt_metrics = dt_metrics,
                                       dt_average = dt_average,
                                       fit_source = "no_such_source",
                                       meta_data_path = meta_data_path,
                                       feat_data_path = feat_data_path,
                                       feature_sets = feature_sets),
      "There was no data for selected drugs."))
  expect_length(warns, 1L)
  expect_match(warns, msg, fixed = TRUE)
  expect_length(res, 0L)

  # several normalization types: one message that names them all
  warns <- testthat::capture_warnings(
    expect_message(
      create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                dt_metrics = dt_metrics,
                                normalization_type_vec = c("RV", "GR"),
                                fit_source = "no_such_source",
                                meta_data_path = meta_data_path,
                                feat_data_path = feat_data_path,
                                feature_sets = feature_sets),
      "There was no data for selected drugs."))
  expect_length(warns, 1L)
  expect_match(warns, "for normalization type 'RV, GR'; the fit sources of the data are: 'gDR'", fixed = TRUE)

  # no normalization type: no data and no warning, as before
  expect_warning(
    expect_message(
      res <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                       dt_metrics = dt_metrics,
                                       normalization_type_vec = character(0),
                                       fit_source = "no_such_source",
                                       meta_data_path = meta_data_path,
                                       feat_data_path = feat_data_path,
                                       feature_sets = feature_sets),
      "There was no data for selected drugs."),
    NA)
  expect_length(res, 0L)

  # a fit source of the table gives no warning and the plots
  expect_warning(
    res <- create_PRISM_plot_list_sa(drug_name_vec = d_names,
                                     dt_metrics = dt_metrics,
                                     dt_average = dt_average,
                                     fit_source = "gDR",
                                     meta_data_path = meta_data_path,
                                     feat_data_path = feat_data_path,
                                     feature_sets = feature_sets),
    NA)
  expect_named(res, c("ls_plot", "ls_assoc_data"))

  # combination data
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  se <- mae[[gDRutils::get_supported_experiments("combo")]]
  dt_metrics_combo <- gDRutils::convert_se_assay_to_dt(se = se, assay_name = "Metrics")
  warns <- testthat::capture_warnings(
    expect_message(
      res <- create_PRISM_plot_list_combo(drug1_name_vec = "drug_011",
                                          drug2_name_vec = "drug_021",
                                          dt_metrics = dt_metrics_combo,
                                          fit_source = "no_such_source",
                                          meta_data_path = meta_data_path,
                                          feat_data_path = feat_data_path,
                                          feature_sets = feature_sets),
      "There was no data for selected drugs combination."))
  expect_length(warns, 1L)
  expect_match(warns, msg, fixed = TRUE)
  expect_length(res, 0L)
})

test_that("the PRISM entry points reject a NULL fit source", {
  meta_data_path <- system.file("testdata/Model.csv", package = "gDRplots")
  feat_data_path <- system.file("testdata", package = "gDRplots")
  feature_sets <- "CRISPRGeneEffect"
  mae <- gDRutils::get_synthetic_data("combo_matrix")
  dt_metrics <- gDRutils::convert_se_assay_to_dt(mae[[gDRutils::get_supported_experiments("sa")]], "Metrics")
  dt_metrics_combo <- gDRutils::convert_se_assay_to_dt(mae[[gDRutils::get_supported_experiments("combo")]],
                                                       "Metrics")

  expect_error(create_PRISM_plot_list_sa(drug_name_vec = "drug_021",
                                         dt_metrics = dt_metrics,
                                         fit_source = NULL,
                                         meta_data_path = meta_data_path,
                                         feat_data_path = feat_data_path,
                                         feature_sets = feature_sets),
               "Assertion on 'fit_source' failed: Must be of type 'string'")
  expect_error(create_PRISM_plot_list_combo(drug1_name_vec = "drug_011",
                                            drug2_name_vec = "drug_021",
                                            dt_metrics = dt_metrics_combo,
                                            fit_source = NULL,
                                            meta_data_path = meta_data_path,
                                            feat_data_path = feat_data_path,
                                            feature_sets = feature_sets),
               "Assertion on 'fit_source' failed: Must be of type 'string'")
})
