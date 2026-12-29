context("A registered readout type drawn with the labels of its record")

# The enzyme-inhibition example of the help page of gDRutils::register_experiment_type() and of the
# custom-fitting vignette of gDRcore: the same record, the same data and the same fit function.
ei_example <- function() {
  set.seed(2)
  ic50 <- c(cmpdA = 0.01, cmpdB = 0.3, cmpdC = 5)
  ei_dt <- data.table::CJ(compound = names(ic50), target = c("PI3Ka", "PI3Kb"),
                          Concentration = 10^seq(-3, 1, length.out = 8))
  ei_dt[, x := 1 / (1 + (Concentration / ic50[compound])^1.2) + stats::rnorm(.N, 0, 0.02)]
  ei_dt[, normalization_type := "EI"]
  gDRutils::convert_dt_to_se(ei_dt, "compound", "target", "Averaged")
}

fit_ei <- function(dt) {
  m <- stats::nls(x ~ 1 / (1 + 10^((log10(Concentration) - logic50) * h)), data = dt,
                  start = list(logic50 = -1, h = 1), algorithm = "port", lower = c(-6, 0.1), upper = c(3, 5))
  cf <- stats::coef(m)
  list(x_0 = 1, x_inf = 0, ec50 = 10^cf[["logic50"]], h = cf[["h"]])
}

register_ei <- function() {
  gDRutils::register_fit_profile("enzyme-inhibition", slicing_cols = "normalization_type",
                                 slicing_values = "EI", input_assay = "Averaged")
  gDRutils::register_experiment_type(
    name = "enzyme-inhibition", key = "ei",
    nested_roles = "concentration",
    assays = list(averaged = "Averaged", metrics = "Metrics"),
    fit_profiles = "enzyme-inhibition",
    required_metadata = character(0),
    normalizations = list(
      list(id = "EI", label = "Enzyme activity (fraction of control)",
           description = "Enzyme activity relative to the uninhibited control: 1 without inhibitor",
           direction = "lower_is_stronger", unit = "dimensionless")
    ),
    metrics = list(
      list(name = "ec50", label = "IC50", better = "lower"),
      list(name = "h", label = "Hill coefficient")
    ),
    description = "Compounds x targets, enzyme activity over a dilution series"
  )
}

test_that("the curves and the metric boxplot of the enzyme-inhibition example carry the labels of its record", {
  gDRutils::with_experiment_types({
    register_ei()
    out <- gDRutils::apply_fit(ei_example(), fit_ei, "enzyme-inhibition", output_assay = "Metrics",
                               fit_source = "nls")
    gDRutils::validate_SE(out, data_type = "enzyme-inhibition")
    # the compound and the target are the drug and the cell line of the plots
    gDRutils::with_identifiers(
      list(drug = "compound", drug_name = "compound", cellline = "target", cellline_name = "target"), {
        dt_metrics <- gDRutils::convert_se_assay_to_dt(out, "Metrics")
        dt_average <- gDRutils::convert_se_assay_to_dt(out, "Averaged")
        expect_true(all(c("x_0", "x_inf", "ec50", "h") %in% names(dt_metrics)))
        # the boxplots colour by the mechanism of action, which the example has no column for
        dt_metrics[, drug_moa := "unknown"]

        curves <- plot_dose_response_sa(dt_metrics, dt_average, selection_name = "PI3Ka", group_var = "compound",
                                        fit_source = "nls", experiment_type = "enzyme-inhibition")
        expect_s3_class(curves, "ggplot")
        expect_identical(curves[["labels"]][["y"]], "Enzyme activity (fraction of control)")
        built <- ggplot2::ggplot_build(curves)
        expect_true(any(vapply(built$data, function(layer) "x" %in% names(layer) && NROW(layer) > 8L, logical(1))))

        box <- plot_boxplot_metric_sa(dt_metrics, group_var = "compound", metric = "ec50", fit_source = "nls",
                                      experiment_type = "enzyme-inhibition")
        expect_identical(box[["labels"]][["y"]], "IC50")
        box_h <- plot_boxplot_metric_sa_by_drugs(dt_metrics, metric = "h", fit_source = "nls",
                                                 experiment_type = "ei")
        expect_identical(box_h[["labels"]][["y"]], "Hill coefficient")
      }
    )
  })
})
