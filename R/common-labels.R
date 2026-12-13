# Labels of the concentration axes and of the response axes.
#
# The unit of the concentrations of a drug is stored with the data (gDRutils::get_drug_units()) and
# the label of a normalization type is stored in the record of the experiment type
# (gDRutils::get_experiment_type()). The plot functions get data.tables, not the object they come
# from, so the caller passes what it read: `conc_unit` for the units and `experiment_type` for the
# normalization labels. Without them every label is the one the package has always printed: the
# micromolar unit, and the id of the normalization type. Nothing here reads the object, so nothing
# here can warn about an assumed unit.

# The unit that the labels always showed.
.DEFAULT_CONC_UNIT <- "uM"

# Check the `conc_unit` argument of a plot function and bring it to one form.
#
# `conc_unit` is NULL, one unit (for every drug), a character vector named by drug (the value of the
# drug identifier, for example the G-number, or the drug name), or a data.table with the columns
# `drug` and `unit`, as returned by gDRutils::get_drug_units(). Every unit is checked and written in
# its canonical spelling by gDRutils::normalize_unit(), so "UM" and "uM" are one unit and
# an unknown unit is an error that lists the known ones.
#
# Returns NULL, one unit without a name, or a character vector of units named by drug.
.as_unit_map <- function(conc_unit) {
  if (is.null(conc_unit)) {
    return(NULL)
  }
  if (data.table::is.data.table(conc_unit)) {
    checkmate::assert_names(names(conc_unit), must.include = c("drug", "unit"), .var.name = "conc_unit")
    conc_unit <- stats::setNames(as.character(conc_unit[["unit"]]), as.character(conc_unit[["drug"]]))
    if (!length(conc_unit)) {
      return(NULL)
    }
  }
  checkmate::assert_character(conc_unit, any.missing = FALSE, min.len = 1L, .var.name = "conc_unit")
  if (is.null(names(conc_unit))) {
    checkmate::assert_string(conc_unit, .var.name = "conc_unit")
  } else {
    checkmate::assert_names(names(conc_unit), type = "unique", .var.name = "names(conc_unit)")
  }
  units <- gDRutils::normalize_unit(unname(conc_unit))
  names(units) <- names(conc_unit)
  units
}

# The identifiers of drugs that are known by name. `name_cols` and `id_cols` are the columns of the
# drug slots (for example DrugName and DrugName_2, with Gnumber and Gnumber_2): a drug can be in
# either slot. NA for a drug that the table does not have, or when it has no identifier column.
.drug_ids <- function(dt, drug_names, name_cols, id_cols) {
  found <- name_cols %in% names(dt) & id_cols %in% names(dt)
  if (is.null(dt) || !any(found)) {
    return(rep(NA_character_, length(drug_names)))
  }
  all_names <- unlist(lapply(name_cols[found], function(col) as.character(dt[[col]])), use.names = FALSE)
  all_ids <- unlist(lapply(id_cols[found], function(col) as.character(dt[[col]])), use.names = FALSE)
  all_ids[match(drug_names, all_names)]
}

# The units of the drugs on one axis, in the order of the drugs and without repeats. A drug is
# looked up by its identifier (found in `dt`, see .drug_ids()) and then by its name. A drug that
# `unit_map` does not name has the default unit, as in gDRutils::get_drug_units(), where it reads as
# assumed micromolar. Without a `unit_map`, or without a drug, the unit is the default.
.axis_units <- function(unit_map, dt, drug_names, name_cols, id_cols) {
  if (is.null(unit_map)) {
    return(.DEFAULT_CONC_UNIT)
  }
  if (is.null(names(unit_map))) {
    return(unname(unit_map))
  }
  by_id <- unname(unit_map[.drug_ids(dt, drug_names, name_cols, id_cols)])
  by_name <- unname(unit_map[as.character(drug_names)])
  units <- ifelse(is.na(by_id), by_name, by_id)
  units[is.na(units)] <- .DEFAULT_CONC_UNIT
  if (!length(units)) {
    return(.DEFAULT_CONC_UNIT)
  }
  unique(units)
}

# The text of a unit: the micro sign for the prefix u, as the labels always had it ("uM" is
# written with the micro sign). Several units, for drugs with different units on one axis, are listed.
.unit_label <- function(units) {
  toString(sub("^u", "\U00B5", units))
}

# The unit for a plotmath label. The default unit is the symbol mu followed by M, as the labels
# always had it; any other unit is a string.
.unit_expr <- function(units) {
  if (identical(units, .DEFAULT_CONC_UNIT)) {
    quote(mu * M)
  } else {
    .unit_label(units)
  }
}

# The ticks of the log10 concentration axis of the single-agent curves, for the range `view` that the
# axis shows: the decades from 1e-5 to 100 that the axis always had, and more decades when the data
# reach beyond them, as concentrations in nanomolar do.
.conc_axis_ticks <- function(view) {
  breaks <- seq(min(-5, ceiling(view[1])), max(2, floor(view[2])))
  labels <- vapply(breaks, function(decade) {
    if (decade < -3) sprintf("1e%d", decade) else format(10 ^ decade, scientific = FALSE, trim = TRUE)
  }, character(1))
  list(breaks = breaks, labels = labels)
}

# The label of the axis of one drug of a combination, "<drug> [<unit>]", as text. The drug can be in
# either slot of `dt`.
.drug_axis_text <- function(drug, unit_map, dt) {
  units <- .axis_units(unit_map, dt, drug,
                       c(gDRutils::get_env_identifiers("drug_name"), gDRutils::get_env_identifiers("drug_name2")),
                       c(gDRutils::get_env_identifiers("drug"), gDRutils::get_env_identifiers("drug2")))
  sprintf("%s [%s]", drug, .unit_label(units))
}

# The label of a concentration axis, "<name> [<unit>]", as plotmath.
.conc_axis_label <- function(name, units) {
  bquote(.(name) ~ "[" ~ .(.unit_expr(units)) ~ "]")
}

# Label the concentration and the response axis of the plots of a list; `plt_drugs` has the names of
# the drugs on the concentration axis of each plot. The plots are returned as they are when neither a
# unit nor an experiment type is given.
.label_curve_plots <- function(plt_list, plt_drugs, dt, normalization_type, unit_map, experiment_type) {
  if (is.null(unit_map) && is.null(experiment_type)) {
    return(plt_list)
  }
  conc <- gDRutils::get_env_identifiers("concentration")
  drug_name <- gDRutils::get_env_identifiers("drug_name")
  gnumber <- gDRutils::get_env_identifiers("drug")
  y_label <- .normalization_label(normalization_type, experiment_type)
  for (i in seq_along(plt_list)) {
    units <- .axis_units(unit_map, dt, plt_drugs[[i]], drug_name, gnumber)
    plt_list[[i]] <- plt_list[[i]] +
      ggplot2::xlab(.conc_axis_label(conc, units)) +
      ggplot2::ylab(y_label)
  }
  plt_list
}

# The response label of a normalization type: the label that the record of the experiment type
# declares for it (gDRutils::get_experiment_type()), or `fallback` when no type is given, the type
# is not known (it may not be registered in this session), or the type does not declare the id.
.normalization_label <- function(normalization_type, experiment_type = NULL, fallback = normalization_type) {
  if (is.null(experiment_type)) {
    return(fallback)
  }
  record <- tryCatch(gDRutils::get_experiment_type(experiment_type), error = function(e) NULL)
  declared <- record[["normalizations"]]
  ids <- vapply(declared, function(entry) as.character(entry[["id"]])[1L], character(1))
  hit <- match(normalization_type, ids)
  if (is.na(hit)) {
    return(fallback)
  }
  label <- declared[[hit]][["label"]]
  if (!is.character(label) || length(label) != 1L || is.na(label) || !nzchar(label)) {
    return(fallback)
  }
  label
}

# The title of a normalization type in a report: the registered label, or the titles the report
# always had for relative viability and the GR value, or the id.
.normalization_title <- function(normalization_type, experiment_type = NULL) {
  .normalization_label(
    normalization_type,
    experiment_type,
    fallback = switch(normalization_type,
                      "RV" = "Relative Viability",
                      "GR" = "GR Value",
                      normalization_type)
  )
}
