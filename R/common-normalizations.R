# The normalization type that a plot draws. The plot functions take NULL for the default: the
# normalization types come from the record of the experiment type (gDRutils::get_experiment_type())
# and its first fit profile (gDRutils::get_fit_profile()), not from a list written into the code.

#' Get the normalization types of an experiment type in the order a plot prefers them
#'
#' The values of \code{normalization_type} that the first fit profile of the type slices by come
#' first, in the order of the profile, then the other normalizations that the record declares. For
#' the built-in types the profiles list GR before RV, so GR is the default of a plot, as it was
#' before the types were registered.
#'
#' @param experiment_type string with the name or the key of an experiment type
#'
#' @return character vector of normalization ids, each once
#'
#' @keywords internal
.get_preferred_normalizations <- function(experiment_type) {
  declared <- gDRutils::get_experiment_normalizations(experiment_type)
  profiles <- gDRutils::get_experiment_type(experiment_type)[["fit_profiles"]]
  sliced <- if (length(profiles)) {
    profile <- gDRutils::get_fit_profile(profiles[[1L]])
    if (identical(profile[["slicing_cols"]][1L], "normalization_type")) profile[["slicing_values"]]
  }
  unique(c(intersect(sliced, declared), declared))
}

#' Resolve the normalization type that a plot draws
#'
#' \code{NULL} stands for the first normalization type of \code{experiment_type}
#' (\code{.get_preferred_normalizations}), whatever the rows hold, so that the default of a plot
#' does not change with its data. A normalization type that the experiment type does not declare is
#' an error that names it. One that is declared but not in the rows, the default included, gives a
#' warning that names it, so that an empty plot does not come without a word; for the default, the
#' warning also names a declared normalization type that is in the rows. An experiment type that is not registered
#' keeps the normalization types of the built-in ones, GR and RV; the label of the plot warns about
#' it.
#'
#' @param normalization_type string, or \code{NULL} for the default
#' @param dt data.table with the rows to plot, or \code{NULL}
#' @param experiment_type string with the name or the key of an experiment type, or \code{NULL} for
#'   the single-agent type
#'
#' @section Conditions:
#' The error about an undeclared normalization type has the class
#' \code{gDRplots_normalization_undeclared}; the warning about one that is not in the rows, requested
#' or the default, has the class \code{gDRplots_normalization_absent}.
#'
#' @return string with the normalization type
#'
#' @keywords internal
.resolve_normalization_type <- function(normalization_type,
                                        dt = NULL,
                                        experiment_type = NULL) {
  checkmate::assert_string(normalization_type, null.ok = TRUE)
  checkmate::assert_string(experiment_type, null.ok = TRUE)
  if (is.null(experiment_type)) {
    experiment_type <- gDRutils::get_supported_experiments("sa")
  }
  registered <- gDRutils::get_experiment_types()
  known <- c(names(registered), vapply(registered, function(record) record[["key"]], character(1)))
  preferred <- if (experiment_type %in% known) {
    .get_preferred_normalizations(experiment_type)
  } else {
    .get_preferred_normalizations(gDRutils::get_supported_experiments("sa"))
  }

  present <- if (is.data.frame(dt) && NROW(dt) > 0L && "normalization_type" %in% names(dt)) {
    unique(as.character(stats::na.omit(dt[["normalization_type"]])))
  }

  if (is.null(normalization_type)) {
    default <- preferred[1L]
    if (length(present) && !default %in% present) {
      .warn_normalization_absent(default, present, preferred, experiment_type)
    }
    return(default)
  }
  if (!normalization_type %in% preferred) {
    stop(structure(class = c("gDRplots_normalization_undeclared", "error", "condition"), list(
      message = sprintf(
        paste("normalization_type '%s' is not declared by the experiment type '%s' (declared: %s);",
              "pass the experiment_type that declares it"),
        normalization_type, experiment_type, toString(preferred)
      ),
      call = NULL
    )))
  }
  if (length(present) && !normalization_type %in% present) {
    .warn_normalization_absent(normalization_type, present)
  }
  normalization_type
}

#' Warn that a normalization type is not in the rows to plot
#'
#' For the default of the experiment type (\code{preferred} given), the message also names a declared
#' normalization that is in the rows, so the caller can pass it.
#'
#' @param normalization_type string; the normalization type to plot
#' @param present charvec; the normalization types in the rows
#' @param preferred charvec or NULL; the normalizations of the experiment type, given for its default
#' @param experiment_type string or NULL; the experiment type, given for its default
#' @return NULL, invisibly; called for the warning of class \code{gDRplots_normalization_absent}
#' @keywords internal
.warn_normalization_absent <- function(normalization_type,
                                       present,
                                       preferred = NULL,
                                       experiment_type = NULL) {
  msg <- if (is.null(preferred)) {
    sprintf("normalization_type '%s' is not in the rows to plot (in the rows: %s), so there is nothing to draw",
            normalization_type, toString(present))
  } else {
    sprintf(paste("the default normalization_type '%s' of the experiment type '%s' is not in the rows to plot",
                  "(in the rows: %s), so there is nothing to draw"),
            normalization_type, experiment_type, toString(present))
  }
  alternative <- intersect(preferred, present)
  if (length(alternative)) {
    msg <- sprintf("%s; pass normalization_type = \"%s\" to plot it", msg, alternative[1L])
  }
  warning(structure(class = c("gDRplots_normalization_absent", "warning", "condition"),
                    list(message = msg, call = NULL)))
  invisible(NULL)
}
