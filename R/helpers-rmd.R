#' Prepare markdown chunk based on a list of plots
#'
#' Generates markdown code for displaying plots in a document using \code{knitr::knit()}.
#' The function handles both simple lists of plots and nested lists, allowing for the creation of tabbed
#' sections for grouped plots.
#'
#' @param plt_list A named list of plots. Names will be used as headings for plots/tab groups.
#' If unnamed, ordinal numbers will be used.  Can be nested lists for tabbed output.
#' If a nested list is provided, the inner lists should also be named.
#' @param chunk_name A character string specifying the base name for the generated code chunks. Avoid spaces.
#' @param link_list A named list of links to the location (relative paths) where plots are saved,
#' which when clicked, will be displayed in a new browser tab. It must have the same structure as \code{plt_list}.
#' @param dwn_list A named list of links to location (relative paths) where table or plots are saved,
#' which when clocked, will be downloaded. It must have the same structure as \code{plt_list}.
#' @param saved_plot_list A character vector or list of absolute paths to pre-saved plot files (e.g. SVG).
#' When provided, plots are embedded from these files instead of re-rendering the ggplot objects,
#' which avoids expensive double-rendering and can speed up report generation.
#' Must have the same structure as \code{plt_list}.
#' @param header_level An integer specifying the markdown header level to use (e.g., 1 for `#`, 2 for `##`, etc.).
#' @param tabset_options A character vector of options for the tabset. This is only used
#' when \code{plt_list} is a nested list.
#' Possible values are "unnumbered", "tabset", and "tabset-dropdown".
#'
#' @return A list of character vectors. Each element of the list corresponds to a plot or a
#' group of plots (if \code{plt_list} is nested). Each character vector within the list represents the markdown
#' code to be processed by \code{knitr::knit()}. For nested lists, each element will contain a "header" element
#' and an "items" element. The "header" element is the markdown for the tabset header, and the "items" element
#' is a list of markdown chunks for each tab.
#'
#' @examples
#' \donttest{
#' # Simple list of plots
#' plotlist <- lapply(unique(iris$Species), function(iris_name) {
#'   ggplot2::ggplot(iris[iris$Species == iris_name, c("Sepal.Length", "Sepal.Width")]) +
#'   ggplot2::geom_point(ggplot2::aes(x = Sepal.Length, y = Sepal.Width))
#' })
#' names(plotlist) <- unique(iris$Species)
#'
#' prep_plot_chunk(plotlist, "iris")
#'
#' # Nested list of plots for tabbed output
#' nested_plotlist <- list()
#' for (species in unique(iris$Species)) {
#'   nested_plotlist[[species]] <- list()
#'   nested_plotlist[[species]][["Sepal"]] <- ggplot2::ggplot(iris[iris$Species == species, ],
#'     ggplot2::aes(x = Sepal.Length, y = Sepal.Width)) + ggplot2::geom_point()
#'   nested_plotlist[[species]][["Petal"]] <- ggplot2::ggplot(iris[iris$Species == species, ],
#'     ggplot2::aes(x = Petal.Length, y = Petal.Width)) + ggplot2::geom_point()
#' }
#'
#' prep_plot_chunk(nested_plotlist, "iris_nested", tabset_options = c("tabset", "unnumbered"))
#' }
#' @keywords internal
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @seealso \code{\link[knitr:knit]{knitr::knit}}
#'
#' @export
prep_plot_chunk <- function(plt_list,
                            chunk_name,
                            link_list = NULL,
                            dwn_list = NULL,
                            saved_plot_list = NULL,
                            header_level = 3,
                            tabset_options = c("tabset", "tabset-dropdown")) {

  checkmate::assert_list(plt_list)
  checkmate::assert_list(link_list, null.ok = TRUE)
  checkmate::assert_list(dwn_list, null.ok = TRUE)
  # accepts both list and character vector of paths
  checkmate::assert(
    checkmate::check_list(saved_plot_list, null.ok = TRUE),
    checkmate::check_character(saved_plot_list, null.ok = TRUE)
  )
  checkmate::assert_string(chunk_name)
  checkmate::assert_int(header_level, lower = 1)
  checkmate::assert_character(tabset_options, null.ok = TRUE, any.missing = FALSE,
                              pattern = "unnumbered|tabset|tabset-dropdown|tabset-fade|tabset-pills")

  use_saved <- !is.null(saved_plot_list)
  plt_list_name <- deparse(substitute(plt_list))
  lvl <- strrep("#", header_level)

  # checking if the structure of plt_list and link_list is identical
  link_structure_condition <- if (inherits(plt_list[[1]], "list")) {
    all(unlist(lapply(seq_along(plt_list), function(i) NROW(plt_list[[i]]))) ==
          unlist(lapply(seq_along(link_list), function(i) NROW(link_list[[i]]))))
  } else {
    NROW(plt_list) == NROW(link_list)
  }
  if (!link_structure_condition) link_list <- NULL

  # checking if the structure of plt_list and dwn_list is identical
  dwn_structure_condition <- if (inherits(plt_list[[1]], "list")) {
    all(unlist(lapply(seq_along(plt_list), function(i) NROW(plt_list[[i]]))) ==
          unlist(lapply(seq_along(dwn_list), function(i) NROW(dwn_list[[i]]))))
  } else {
    NROW(plt_list) == NROW(dwn_list)
  }
  if (!dwn_structure_condition) dwn_list <- NULL

  .make_plot_code <- function(saved_path, plt_ref, chunk_label) {
    if (use_saved && !is.null(saved_path) && file.exists(saved_path)) {
      paste0(
        "```{r ", chunk_label, ', echo = FALSE, out.width = "100%"}\n',
        "knitr::include_graphics(", encodeString(saved_path, quote = "\""), ")\n",
        "```\n\n"
      )
    } else {
      sprintf("```{r %s, echo = FALSE}\n%s \n```\n\n", chunk_label, plt_ref)
    }
  }

  lapply(seq_along(plt_list), function(nm) {
    group_name <- if (is.null(names(plt_list)[nm])) {
      nm
    } else {
      .escape_md_text(names(plt_list)[nm])
    }
    if (inherits(plt_list[[nm]], "list")) {
      # nested list - use tabset options
      header <- if (is.null(tabset_options)) {
        sprintf("%s %s\n\n", lvl, group_name)
      } else {
        tabset_string <- paste0("{.", paste(tabset_options, collapse = " ."), "}")
        sprintf("%s %s %s\n\n", lvl, group_name, tabset_string)
      }

      item_chunks <- lapply(seq_along(plt_list[[nm]]), function(i_nm) {
        item_name <- if (is.null(names(plt_list[[nm]])[i_nm])) {
          i_nm
        } else {
          .escape_md_text(names(plt_list[[nm]])[i_nm])
        }

        chunk_label <- sprintf("%s_%s_%s",
          chunk_name,
          formatC(nm, width = nchar(NROW(plt_list)) + 1, flag = "0"),
          formatC(i_nm, width = nchar(NROW(plt_list[[nm]])) + 1, flag = "0")
        )
        plt_ref <- sprintf("%s[[%d]][[%d]]", plt_list_name, nm, i_nm)
        saved_path <- if (use_saved) saved_plot_list[[nm]][[i_nm]] else NULL

        chunk <- c(
          sprintf("%s# %s\n", lvl, item_name),
          if (!is.null(link_list)) c(create_zoom_link(link_list[[nm]][[i_nm]]), "\n"),
          if (!is.null(dwn_list)) c(create_download_link(dwn_list[[nm]][[i_nm]]), "\n"),
          .make_plot_code(saved_path, plt_ref, chunk_label)
        )
        paste(chunk, collapse = "\n")
      })

      c(header, unlist(item_chunks))

    } else {
      # not nested - no tabset, access element by index
      chunk_label <- sprintf("%s_%s",
        chunk_name,
        formatC(nm, width = nchar(NROW(plt_list)) + 1, flag = "0")
      )
      plt_ref <- sprintf("%s[[%d]]", plt_list_name, nm)
      saved_path <- if (use_saved) saved_plot_list[[nm]] else NULL

      chunk <- c(
        sprintf("%s %s\n", lvl, group_name),
        if (!is.null(link_list)) c(create_zoom_link(link_list[[nm]]), "\n"),
        if (!is.null(dwn_list)) c(create_download_link(dwn_list[[nm]]), "\n"),
        .make_plot_code(saved_path, plt_ref, chunk_label)
      )
      paste(chunk, collapse = "\n")
    }
  })
}


#' Prepare markdown chunk based on the nested plots list
#'
#' Function output should be generated with \code{knitr::knit(text = unlist(<result>))}
#'
#' The header of a \code{normalization_type} (the third level of \code{plt_list}) is the label that
#' \code{experiment_type} declares for it, or the id of the normalization type, as it is named in
#' \code{plt_list}, if the experiment type declares none. Without a declared label, the ids "RV" and
#' "GR" have the headers "Relative Viability" and "GR Value", and any other id is its own header.
#'
#' @param plt_list named list with generated plots to be shown in tabs; list of plots in nested
#'   hierarchy, where last 4th level is plot and 3rd level is \code{normalization_type} described by
#'   one of: "GR" ("GR Value") or "RV" ("Relative Viability"), or by another id of a normalization
#'   type, which is its own header
#' @inheritParams prep_plot_chunk
#' @param experiment_type string with the name or the key of an experiment type registered in gDRutils
#'   (for example \code{"single-agent"} or \code{"sa"}; \code{gDRutils::get_supported_experiments()}
#'   lists the built-in types); the headers of the third level then show the label that the type
#'   declares for each \code{normalization_type}
#'   (\code{\link[gDRutils:get_experiment_type]{gDRutils::get_experiment_type}}). \code{NULL} (default)
#'   keeps the headers "Relative Viability" and "GR Value". A header that the type does not declare has
#'   the same text as without the type, and a type that is not registered gives a warning and the
#'   same headers as without the type.
#'
#' @examples
#' \donttest{
#' mae <- gDRutils::get_synthetic_data("small")
#' se <- mae[[gDRutils::get_supported_experiments("sa")]]
#' dt_metrics <- gDRutils::convert_se_assay_to_dt(se, "Metrics")
#'
#' # help function
#' plot_col <- function(tab_plt, norm_type, col = "red") {
#'   tab_plt <- data.table::melt(
#'     data = tab_plt[normalization_type == norm_type][, c("rId", "xc50", "x_mean", "x_max")],
#'     id = "rId")
#'   plt <- ggplot2::ggplot(tab_plt, ggplot2::aes(x = variable, y = value)) +
#'     ggplot2::geom_col(fill = col)
#'   return(plt)
#' }
#'
#' # creating nested list with plots
#' plotlist <- list()
#' ls_color <- c("darkred", "orange", "darkcyan")
#' for (drug in unique(dt_metrics$DrugName)) {
#'   for (cl in unique(dt_metrics$CellLineName)) {
#'     tab_plot <- dt_metrics[DrugName == drug & CellLineName == cl]
#'
#'     plt_GR <- lapply(ls_color, function(col) plot_col(tab_plot, "RV", col))
#'     names(plt_GR) <- sprintf("%s_%s", "GR", ls_color)
#'     plt_RV <- lapply(ls_color, function(col) plot_col(tab_plot, "RV", col))
#'     names(plt_RV) <- sprintf("%s_%s", "RV", ls_color)
#'
#'     plotlist[[drug]][[cl]][["RV"]] <- plt_RV
#'     plotlist[[drug]][[cl]][["GR"]] <- plt_GR
#'   }
#' }
#'
#' prep_nested_plot_chunk(plotlist, "metric_value")
#'
#' prep_nested_plot_chunk(plotlist, "metric_value")
#'
#' }
#' @return list of character vectors - input for \code{knitr::knit}
#'
#' @keywords internal
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @seealso \code{\link[knitr:knit]{knitr::knit}}
#'
#' @export
prep_nested_plot_chunk <- function(plt_list,
                                   chunk_name,
                                   link_list = NULL,
                                   dwn_list = NULL,
                                   header_level = 2,
                                   experiment_type = NULL) {
  checkmate::assert_list(plt_list)
  checkmate::assert_named(plt_list)
  checkmate::assert_string(chunk_name)
  checkmate::assert_list(link_list, null.ok = TRUE)
  checkmate::assert_list(dwn_list, null.ok = TRUE)
  checkmate::assert_int(header_level, lower = 1)
  checkmate::assert_string(experiment_type, null.ok = TRUE)

  lvl_1 <- strrep("#", header_level)
  lvl_2 <- strrep("#", header_level + 1)
  lvl_3 <- strrep("#", header_level + 2)
  lvl_4 <- strrep("#", header_level + 3)
  plt_list_name <- deparse(substitute(plt_list))

  # checking if the structure of plt_list and link_list is identical
  link_structure_condition <-
    all(
      names(plt_list) %in% names(link_list),
      vapply(names(plt_list), function(nm) {
        all(names(plt_list[[nm]]) == names(link_list[[nm]]),
            vapply(names(plt_list[[nm]]), function(nm_2) {
              all(names(plt_list[[nm]][[nm_2]]) == names(link_list[[nm]][[nm_2]]),
                  vapply(names(plt_list[[nm]][[nm_2]]), function(nm_3) {
                    all(names(plt_list[[nm]][[nm_2]][[nm_3]]) == names(link_list[[nm]][[nm_2]][[nm_3]]))
                  }, logical(1))
              )
            }, logical(1))
        )
      }, logical(1))
    )
  if (!link_structure_condition) link_list <- NULL

  lapply(seq_along(plt_list), function(i_1) {
    nm_1 <- names(plt_list)[i_1]
    c(
      sprintf("%s %s {.tabset}\n\n", lvl_1, .escape_md_text(nm_1)),
      unlist(
        lapply(seq_along(plt_list[[i_1]]), function(i_2) {
          nm_2 <- names(plt_list[[i_1]])[i_2]
          c(
            sprintf("%s %s {.tabset .tabset-fade .tabset-pills}\n\n", lvl_2, .escape_md_text(nm_2)),
            unlist(
              lapply(seq_along(plt_list[[i_1]][[i_2]]), function(i_norm) {
                nm_norm <- names(plt_list[[i_1]][[i_2]])[i_norm]
                # the header is Markdown, so the label is escaped like the names; a plot axis shows it as it is
                norm_fallback <- if (nm_norm %in% names(.NORMALIZATION_TITLES)) {
                  .NORMALIZATION_TITLES[[nm_norm]]
                } else {
                  nm_norm
                }
                norm_title <- .escape_md_text(.get_normalization_label(nm_norm, experiment_type, norm_fallback))
                c(
                  sprintf("%s %s {.tabset .tabset-dropdown}\n\n", lvl_3, norm_title),
                  unlist(
                    lapply(seq_along(plt_list[[i_1]][[i_2]][[i_norm]]), function(i_vis) {
                      nm_vis <- names(plt_list[[i_1]][[i_2]][[i_norm]])[i_vis]

                      # names are data: the label and the plot reference are built from indices only
                      chunk_label <- sprintf("%s__%d_%d_%d_%d", chunk_name, i_1, i_2, i_norm, i_vis)

                      link_vis <- if (!is.null(link_list)) {
                        c(create_zoom_link(link_list[[nm_1]][[nm_2]][[nm_norm]][[nm_vis]]), "\n")
                      } else {
                        ""
                      }

                      link_dwn <- if (!is.null(dwn_list[[nm_1]][[nm_2]][[nm_norm]][[nm_vis]])) {
                        c(create_download_link(dwn_list[[nm_1]][[nm_2]][[nm_norm]][[nm_vis]]), "\n")
                      } else {
                        ""
                      }

                      plt_ref <- sprintf("%s[[%d]][[%d]][[%d]][[%d]]",
                                         plt_list_name, i_1, i_2, i_norm, i_vis)

                      chunk <- c(
                        sprintf("%s %s \n\n", lvl_4, .escape_md_text(nm_vis)),
                        link_vis,
                        link_dwn,
                        sprintf("```{r %s, echo = FALSE}\n", chunk_label),
                        sprintf("%s \n```\n\n", plt_ref)
                      )

                      paste(chunk, collapse = "\n")
                    })
                  )
                )
              })
            )
          )
        })
      )
    )
  })
}

#' Escape a name for use as markdown text
#'
#' Drug, cell-line and other data names end up in report headers that are passed to
#' \code{knitr::knit()} and then to pandoc. Backticks there would run as inline R code, a newline
#' could open a new code chunk, and braces, brackets or HTML would be read as markup. The function
#' turns control characters (newlines included) into spaces and replaces the characters with a
#' meaning in markdown, HTML or knitr by HTML entities, which pandoc renders as the original
#' characters. Quotes are encoded too, so pandoc does not curl them (a prime in a chemical name
#' stays a prime). Common punctuation such as \code{-}, \code{_}, \code{.} and parentheses is kept.
#'
#' @param x character (or coercible) vector
#'
#' @return character vector of the same length, safe to paste into markdown text
#'
#' @keywords internal
.escape_md_text <- function(x) {
  x <- gsub("[[:cntrl:]]+", " ", as.character(x))
  .encode_html_entities(x, c("&", "<", ">", "\\", "`", "*", "[", "]", "{", "}", "$", "#", "~", "^", "@", "|",
                              "\"", "'"))
}

#' Escape a value for use inside a double-quoted HTML attribute
#'
#' Keeps the value the browser sees unchanged (a link still points to the same file), while a
#' quote cannot close the attribute and a backtick or newline cannot be read by
#' \code{knitr::knit()} as inline code or a code chunk.
#'
#' @param x character (or coercible) vector
#'
#' @return character vector of the same length
#'
#' @keywords internal
.escape_html_attr <- function(x) {
  .encode_html_entities(as.character(x), c("&", "\"", "'", "<", ">", "`", "\n", "\r"))
}

#' Replace characters by numeric HTML entities
#'
#' Works character by character in a single pass, so the entities it inserts are never escaped again.
#'
#' @param x character vector
#' @param chars character vector of single characters to replace
#'
#' @return character vector of the same length as \code{x}
#'
#' @keywords internal
.encode_html_entities <- function(x, chars) {
  vapply(strsplit(x, "", fixed = TRUE), function(ch) {
    hit <- ch %in% chars
    ch[hit] <- sprintf("&#%d;", vapply(ch[hit], utf8ToInt, integer(1)))
    paste(ch, collapse = "")
  }, character(1), USE.NAMES = FALSE)
}

#' Escape colon and hash
#'
#' @param x String
#'
#' @examples
#' escape_special_characters("ABC:123")
#' escape_special_characters("AD_12")
#' escape_special_characters("AD#12")
#' escape_special_characters("AD/12")
#'
#' @return Original string with \code{:}s and \code{#}s and \code{/}s escaped
#'
#' @keywords internal
#'
#' @export
escape_special_characters <- function(x) {
  checkmate::assert_string(x)
  if (grepl("\\:", x)) x <- gsub(pattern = "\\:", replacement = "[colon]", x = x)
  if (grepl("\\/", x)) x <- gsub(pattern = "\\/", replacement = "[slash]", x = x)
  if (grepl("#", x)) x <- gsub(pattern = "#", replacement = "[hash]", x = x)
  x
}

#' Replace spaces with another character
#'
#' @param x String where matches are sought
#' @param replacement String replacement for spaces
#'
#' @examples
#' neutralize_spaces("GDC-123|Abc x G01234")
#' neutralize_spaces("MNO-321P 789R YY#1 ")
#' neutralize_spaces("drug_001 x drug_002", ".")
#'
#' @return String with spaces replaced by the specified character
#'
#' @keywords internal
#'
#' @export
neutralize_spaces <- function(x,
                              replacement = "_") {
  checkmate::assert_string(x)
  checkmate::assert_string(replacement)
  gsub(" ", replacement, trimws(x))
}

#' Estimate the optimal plot size (either ggplot or pheatmap) for saving plots
#'
#' For a panel of plots combined with \code{patchwork}, the size grows with
#' the number of rows and columns in the panel.
#'
#' @param plt a ggplot (including patchwork) or pheatmap object
#' @param base_width an integer with default base_width
#' @param base_height an integer with default base_height
#' @param scale_factor an integer with default scale_factor
#'
#' @return named vector with optimal width and height used
#'    in the \code{\link[ggplot2:ggsave]{ggplot2::ggsave}} function
#'
#' @examples
#' p <- ggplot2::ggplot(mtcars, ggplot2::aes(mpg, wt)) + ggplot2::geom_point()
#' estimate_plot_size(p)
#'
#' @keywords internal
#'
#' @author Bartosz Czech \email{czech.bartosz@@external.gene.com}
#'
#' @export
estimate_plot_size <- function(plt,
                               base_width = 10,
                               base_height = 6,
                               scale_factor = 0.5) {

  checkmate::assert_multi_class(plt, c("ggplot", "pheatmap"))
  checkmate::assert_numeric(base_width, lower = 0, finite = TRUE)
  checkmate::assert_numeric(base_height, lower = 0, finite = TRUE)
  checkmate::assert_numeric(scale_factor, lower = 0, finite = TRUE)

  if (inherits(plt, "patchwork")) {
    # A patchwork object is the last plot of the panel; other plots are stored in `patches`
    num_plots <- length(plt$patches$plots) + 1L
    num_cols <- plt$patches$layout$ncol
    if (is.null(num_cols)) {
      num_rows <- plt$patches$layout$nrow
      num_cols <- if (is.null(num_rows)) ceiling(sqrt(num_plots)) else ceiling(num_plots / num_rows)
    }
    num_cols <- min(num_cols, num_plots)
    num_rows <- ceiling(num_plots / num_cols)
    estimated_width <- max(base_width, num_cols * .get_setting("PATCHWORK_PANEL_WIDTH"))
    estimated_height <- max(base_height, num_rows * .get_setting("PATCHWORK_PANEL_HEIGHT"))
  } else if (inherits(plt, "ggplot")) {
    # Count groups from plot data without expensive ggplot_build()
    layer_data <- if (length(plt$layers) > 0) plt$layers[[1]]$data else NULL
    if (is.null(layer_data) || inherits(layer_data, "waiver")) {
      layer_data <- plt$data
    }
    num_elements <- tryCatch({
      mapping <- plt$mapping
      group_var <- if ("colour" %in% names(mapping)) {
        rlang::as_name(mapping[["colour"]])
      } else if ("group" %in% names(mapping)) {
        rlang::as_name(mapping[["group"]])
      } else {
        NULL
      }
      if (!is.null(group_var) && group_var %in% names(layer_data)) {
        length(unique(layer_data[[group_var]]))
      } else {
        1L
      }
    }, error = function(e) 1L)
    estimated_width <- base_width + num_elements * scale_factor
    estimated_height <- base_height + num_elements * scale_factor
  } else if (inherits(plt, "pheatmap")) {
    # For pheatmap objects
    matrix_position <- which(plt$gtable$layout$name == "matrix")
    matrix_dim <- dim(plt$gtable$grobs[[matrix_position]]$children[[1]]$gp$fill)
    num_rows <- matrix_dim[[1]]
    num_cols <- matrix_dim[[2]]
    estimated_width <- base_width + num_cols * scale_factor
    estimated_height <- base_height + num_rows * scale_factor
  }
  return(c(width = estimated_width, height = estimated_height))
}

#' Save gDR plots to a specified path
#'
#' @param plt A plot object; either a ggplot2 or pheatmap object.
#' @param path A string specifying the path where the plot should be saved.
#' @param format A string specifying the format for saving the plot; either "svg", "png", or "pdf". Default is "svg".
#'
#' @return \code{NULL}
#'
#' @examples
#' tmp_dir <- file.path(tempdir(), "plot_dir")
#' dir.create(tmp_dir, showWarnings = FALSE)
#' p <- ggplot2::ggplot(mtcars, ggplot2::aes(mpg, wt)) + ggplot2::geom_point()
#' save_plot(plt = p, path = paste(tmp_dir, "mtcars_scatter", sep = "/"), format = "png")
#'
#' @keywords internal
#' @seealso \code{\link[ggplot2:ggsave]{ggplot2::ggsave}}
#'
#' @export
save_plot <- function(plt, path, format = "svg") {
  checkmate::assert_multi_class(plt, c("ggplot", "pheatmap", "gtable", "grob"))
  checkmate::assert_string(path)
  checkmate::assert_choice(format, choices = c("svg", "png", "pdf"))

  # Check if the directory exists and has write access
  dir_path <- dirname(path)
  if (!dir.exists(dir_path)) {
    stop("The specified directory does not exist.")
  }

  if (file.access(dir_path, 2) != 0) {
    stop("The specified directory does not have write access.")
  }

  # Estimate plot size
  if (inherits(plt, c("gtable", "grob")) && !inherits(plt, c("ggplot", "pheatmap"))) {
    plot_size <- c(
      width = .get_setting("DEFAULT_GROB_WIDTH"),
      height = .get_setting("DEFAULT_GROB_HEIGHT")
    )
  } else {
    plot_size <- estimate_plot_size(plt)
  }

  filename <- paste(path, format, sep = ".")

  # Save the plot in the specified format
  ggplot2::ggsave(filename = filename,
                  plot = plt,
                  units = "in",
                  width = plot_size[["width"]],
                  height = plot_size[["height"]],
                  dpi = 300,
                  limitsize = FALSE,
                  device = format)

  invisible(NULL)
}

#' Extract path of the executed R file
#'
#' @param test_mode logical flag whether the function be run in the test mode
#'
#' @return string with the path to the executed Rscript file
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' get_r_file_path()
#' }
#'
#' @export
get_r_file_path <- function(test_mode = FALSE) {
  checkmate::assert_flag(test_mode)

  # on Rstudio
  fpath <- if (.Platform$GUI == "RStudio" && !test_mode) {
    rstudioapi::getActiveDocumentContext()$path
  } else {
    # in terminal/test mode
    ca <- commandArgs()
    fpath <- strsplit(ca[grepl("^--file=", ca)], "=")[[1]][2]
    tools::file_path_as_absolute(fpath)
  }
  checkmate::assert_file_exists(fpath)
  fpath
}

#' Prepare markdown chunk based on a doubly nested list of tables
#'
#' Generates markdown code for displaying tables in a document using `knitr::knit()`.
#' Handles doubly nested lists, allowing for tabbed sections for cell lines and then metrics.
#' The inner header level (for metrics) is automatically set to one level greater than the outer header level.
#'
#' @inheritParams prep_plot_chunk
#' @param tbl_list A doubly nested named list of tables. The outer list represents cell lines,
#'   and the inner lists represent metrics. Names are used as headings.
#' @param sorting_opts A vector specifying global sorting options for all tables.
#'   Column names can be preceded by "-" to indicate descending order.
#'
#' @return A list of character vectors. Each element corresponds to a cell line. Each character vector
#'   represents markdown code for the cell line's tabset.
#'
#' @examples
#' nested_tables <- list(
#'   CellLine1 = list(MetricA = mtcars[1:5, ], MetricB = mtcars[6:10, ]),
#'   CellLine2 = list(MetricC = iris[1:5, ], MetricD = iris[6:10, ])
#' )
#' sorting_options <- c("cyl", "-hp")
#' prep_double_table_chunk(nested_tables, "nested_tables", header_level = 2,
#'   tabset_options = "tabset", sorting_opts = sorting_options)
#'
#' @keywords internal
#'
#' @author Bartosz Czech \email{czech.bartosz@@external.gene.com}
#'
#' @export
prep_double_table_chunk <- function(tbl_list,
                                    chunk_name,
                                    dwn_list = NULL,
                                    header_level = 3,
                                    tabset_options = c("tabset", "tabset-dropdown"),
                                    sorting_opts = NULL) {

  checkmate::assert_list(tbl_list, min.len = 1)
  checkmate::assert_string(chunk_name)
  checkmate::assert_list(dwn_list, null.ok = TRUE)
  checkmate::assert_int(header_level, lower = 1)
  checkmate::assert_character(tabset_options, null.ok = TRUE, any.missing = FALSE,
                              pattern = "unnumbered|tabset|tabset-dropdown")
  checkmate::assert_character(sorting_opts, null.ok = TRUE)

  tbl_list_name <- deparse(substitute(tbl_list))
  lvl <- strrep("#", header_level)
  inner_lvl <- strrep("#", header_level) # Inner level is one greater

  # checking if the structure of plt_list and dwn_list is identical
  dwn_structure_condition <- all(names(tbl_list) %in% names(dwn_list))
  if (!dwn_structure_condition) dwn_list <- NULL

  lapply(seq_along(tbl_list), function(i_cl) {
    cell_line <- names(tbl_list)[i_cl]
    tabset_string <- if (is.null(tabset_options)) {
      ""
    } else {
      paste0("{.", paste(tabset_options, collapse = " ."), "}")
    }

    header <- c(
      sprintf("%s %s %s\n\n", lvl, .escape_md_text(cell_line), tabset_string),
      if (!is.null(dwn_list)) c(create_download_link(dwn_list[[cell_line]]), "\n")
    )

    item_chunks <- lapply(seq_along(tbl_list[[i_cl]]), function(i_metric) {
      metric <- names(tbl_list[[i_cl]])[i_metric]
      # names are data: the label and the table reference are built from indices only
      tbl_ref <- sprintf("%s[[%d]][[%d]]", tbl_list_name, i_cl, i_metric)

      if (!is.null(sorting_opts) && length(sorting_opts) > 0) {
        sort_orders <- ifelse(grepl("^-", sorting_opts), "desc", "asc")
        sorted_columns <- gsub("^-", "", sorting_opts)

        # check for column existence and filter out non-existing columns
        available_columns <- names(tbl_list[[i_cl]][[i_metric]])
        valid_indices <- match(sorted_columns, available_columns, nomatch = 0)
        valid_indices <- valid_indices[valid_indices > 0]
        sort_orders <- sort_orders[match(sorted_columns, available_columns, nomatch = 0) > 0]

        if (length(valid_indices) > 0) {
          order_list <- lapply(seq_along(valid_indices), function(i) {
            list(valid_indices[i], sort_orders[i])
          })
        } else {
          order_list <- NULL
        }
      } else {
        order_list <- NULL
      }

      chunk <- c(
        sprintf("%s# %s\n", inner_lvl, .escape_md_text(metric)),
        sprintf("```{r %s_%d_%d, echo = FALSE}\n%s \n```\n\n",
                chunk_name,
                i_cl,
                i_metric,
                paste0(
                  "DT::formatRound(",
                  "generate_datatable(",
                  tbl_ref, ", ",
                  "options = ",
                  paste0("list(scrollX = TRUE, dom = \"t\"",
                         if (!is.null(order_list)) paste0(", order = ", deparse(order_list)),
                         ")"),
                  "), ",
                  "columns = names(Filter(is.numeric, ", tbl_ref, ")), ",
                  "digits = 5)"
                )
        )
      )
      paste(chunk, collapse = "\n")
    })

    c(paste(header, collapse = "\n"), unlist(item_chunks))
  })
}

#' Prepare markdown chunk with zoom link
#'
#' Generate markdown code for html link item which when clicked opens plot in new browser.
#' The function output should be wrapped in \code{knitr::knit()}.
#'
#' @param img_path string with relative path to file with plot to be shown
#' @param link_txt string with text describing link
#'
#' @return string with html link code
#'
#' @keywords internal
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @seealso \code{\link[knitr:knit]{knitr::knit}}
#'
#' @examples
#' create_zoom_link("plots/scatter.svg")
#' create_zoom_link(NA)
#'
#' @export
create_zoom_link <- function(img_path,
                             link_txt = "Zoom In for Details") {
  checkmate::assert_string(img_path, na.ok = TRUE)
  checkmate::assert_string(link_txt)

  if (is.na(img_path)) {
    ""
  } else {
    sprintf("<a href=\"%s\" target=\"_blank\">\U1F50D %s</a>",
            .escape_html_attr(img_path), link_txt)
  }
}

#' Prepare markdown chunk with download link
#'
#' Generate markdown code with a html link item that, when clicked, downloads a file.
#' The function output should be wrapped in \code{knitr::knit()}.
#'
#' @param dwn_path string with relative path to file with plot to be downloaded
#' @param link_txt string with text describing link
#'
#' @return string with html download code
#'
#' @keywords internal
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @seealso \code{\link[knitr:knit]{knitr::knit}}
#'
#' @examples
#' create_download_link("tables/results.xlsx")
#' create_download_link(NA)
#'
#' @export
create_download_link <- function(dwn_path,
                                 link_txt = "Download Table") {
  checkmate::assert_string(dwn_path, na.ok = TRUE)
  checkmate::assert_string(link_txt)

  if (is.na(dwn_path)) {
    ""
  } else {
    sprintf("<a href=\"%s\" download>\U0001F4BE %s</a>",
            .escape_html_attr(dwn_path), link_txt)
  }
}


#' Prepare list of names or paths
#'
#' This function can creates lists that can be used as an input to \code{\link{prep_plot_chunk}} -
#' param \code{link_list} and \code{dwn_list}.
#' Depending on the inputs, outputted string will have a format:
#' \emph{<path_file><prefix><name of item on the list>}\strong{.}\emph{<file_format>}
#' Note: An unnamed item in the list will be numbered.
#'
#' @inheritParams prep_plot_chunk
#' @param prefix string to be added as prefix to the name of file
#' @param path_file string path to directory, where data will be read from
#' @param file_format string specifying the format of file
#'
#' @return list of strings describing names or paths depending on the input; the list is structured
#' like the input \code{plt_list} and retains the same names as \code{plt_list}.
#'
#' @examples
#' # Simple list of plots
#' plotlist <- lapply(unique(iris$Species), function(iris_name) {
#'   ggplot2::ggplot(iris[iris$Species == iris_name, c("Sepal.Length", "Sepal.Width")]) +
#'     ggplot2::geom_point(ggplot2::aes(x = Sepal.Length, y = Sepal.Width))
#' })
#'
#' prep_filename_path(plt_list = plotlist,
#'                    prefix = "iris__",
#'                    path_file = file.path(".", "plots"))
#'
#' # Nested list of plots for tabbed output
#' nested_plotlist <- list()
#' for (species in unique(iris$Species)) {
#'   nested_plotlist[[species]] <- list()
#'   nested_plotlist[[species]][["Sepal"]] <-
#'     ggplot2::ggplot(iris[iris$Species == species, ],
#'                     ggplot2::aes(x = Sepal.Length, y = Sepal.Width)) + ggplot2::geom_point()
#'   nested_plotlist[[species]][["Petal"]] <-
#'     ggplot2::ggplot(iris[iris$Species == species, ],
#'                     ggplot2::aes(x = Petal.Length, y = Petal.Width)) + ggplot2::geom_point()
#' }
#'
#' prep_filename_path(plt_list = nested_plotlist,
#'                    file_format = "png")
#'
#' @keywords internal
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @seealso \code{\link{prep_plot_chunk}}
#'
#' @export
prep_filename_path <- function(plt_list,
                               prefix = NULL,
                               path_file = NULL,
                               file_format = NULL) {

  checkmate::assert_list(plt_list)
  checkmate::assert_string(prefix, null.ok = TRUE)
  checkmate::assert_string(path_file, null.ok = TRUE)
  checkmate::assert_string(file_format, null.ok = TRUE)

  ls_file_name <- lapply(seq_along(plt_list), function(nm) {
    lvl1_name <- if (is.null(names(plt_list)[nm])) {
      nm
    } else {
      names(plt_list)[nm]
    }
    if (inherits(plt_list[[nm]], "list")) {

      ls_nested <- lapply(seq_along(plt_list[[nm]]), function(i_nm) {
        lvl2_name <- if (is.null(names(plt_list[[nm]])[i_nm])) {
          i_nm
        } else {
          names(plt_list[[nm]])[i_nm]
        }
        # file name part
        file_name_part <- if (is.null(file_format)) {
          lvl2_name
        } else {
          paste(lvl2_name, file_format, sep = ".")
        }
        file_name <- paste0(prefix, neutralize_spaces(as.character(file_name_part)))
        # path
        if (is.null(path_file)) {
          file_name
        } else {
          file.path(path_file, file_name)
        }
      })

      if (is.null(names(plt_list[[nm]]))) {
        names(ls_nested) <- seq_along(plt_list[[nm]])
      } else {
        names(ls_nested) <- names(plt_list[[nm]])
      }

      ls_nested
    } else {
      # file name
      file_name_part <- if (is.null(file_format)) {
        lvl1_name
      } else {
        paste(lvl1_name, file_format, sep = ".")
      }
      file_name <- paste0(prefix, neutralize_spaces(as.character(file_name_part)))
      # path
      if (is.null(path_file)) {
        file_name
      } else {
        file.path(path_file, file_name)
      }
    }
  })

  if (is.null(names(plt_list))) {
    names(ls_file_name) <- seq_along(plt_list)
  } else {
    names(ls_file_name) <- names(plt_list)
  }
  # final
  ls_file_name
}

#' Generate a customized datatable
#'
#' This function creates a \code{DT::datatable} object with default settings for
#' horizontal scrolling (\code{scrollX = TRUE}) and no table controls (\code{dom = "t"}).
#' It supports input data of types \code{data.table} or \code{DFrame}.
#' Additional options and arguments can be passed to customize the table further.
#'
#' @param tab A dataset to be displayed in the datatable. Must be of class
#'   \code{data.table} or \code{DFrame}.
#' @param options A list of options to customize the DataTable. Defaults to
#'   \code{list(scrollX = TRUE, dom = "ftip")} - to display the search box, the table itself, information
#'   about the number of rows and pagination
#' @param width A character string specifying the width of the table. Defaults to "100\%".
#' @param col_to_round A character vector with the names of the columns whose values should be rounded.
#' @param digits A numeric value indicating the number of decimal places to be used for rounding
#' @param ... Additional arguments passed to \code{DT::datatable}.
#'
#' @return A \code{DT::datatable} object.
#' @examples
#' generate_datatable(data.table::data.table(iris))
#'
#' @keywords internal
#'
#' @author Bartosz Czech \email{czech.bartosz@@external.gene.com}
#'
#' @export
generate_datatable <- function(tab,
                               options = list(scrollX = TRUE, dom = "ftip"),
                               width = "100%",
                               col_to_round = NULL,
                               digits = 3,
                               ...) {
  checkmate::assert(
    checkmate::check_class(tab, "data.table"),
    checkmate::check_class(tab, "DFrame"),
    combine = "or"
  )
  checkmate::assert_list(options, null.ok = TRUE)
  checkmate::assert_string(width, null.ok = FALSE, pattern = "^[0-9]*%$|^[0-9]*px$")
  num_col <- names(tab)[vapply(names(tab), function(nm) is.numeric(tab[[nm]]), logical(1))]
  checkmate::assert_subset(col_to_round, choices = num_col)
  checkmate::assert_number(digits, lower = 0)

  tab_fin <- data.table::copy(data.table::as.data.table(tab))

  if (!is.null(col_to_round)) {
    tab_fin[, (col_to_round) := lapply(.SD, round, digits), .SDcols = col_to_round]
  }

  DT::datatable(tab_fin, options = options, width = width, ...)
}

#' Prepare summary table with statistically significant associations
#'
#' @param dir_path A string path to the directory containing files with associations data.
#' @param ls_file A character vector with names of files containing associations data.
#' @param alpha A numeric cutoff to identify statistically significant correlations
#' @param n_stat_sig_row A numeric value specifying the maximum number of statistically
#'    significant associations (rows) to include from each file.
#' @param read_file_fun A function to read the data from file; default is \code{readxl::read_excel}
#' @param as_list A logical flag indicating whether the result should be returned
#'    as a list or as a table.
#'
#' @return A \code{DT::datatable} object.
#'
#' @keywords internal
#'
#' @author Janina Smoła \email{janina.smola@@external.roche.com}
#'
#' @examples
#' dir_path <- system.file("testdata", package = "gDRplots")
#' ls_file <- list.files(dir_path, pattern = "[.]xlsx$")
#' prep_assoc_summary(dir_path = dir_path, ls_file = ls_file)
#'
#' @export
prep_assoc_summary <- function(dir_path,
                               ls_file,
                               alpha = 0.05,
                               n_stat_sig_row = 10,
                               read_file_fun = readxl::read_excel,
                               as_list = FALSE) {

  checkmate::assert_directory_exists(dir_path)
  checkmate::assert_character(ls_file)
  checkmate::assert_number(alpha, lower = 0, upper = 1, finite = TRUE)
  checkmate::assert_number(n_stat_sig_row, lower = 1)
  checkmate::assert_function(read_file_fun)
  checkmate::assert_flag(as_list)

  if (NROW(ls_file) == 1 && nchar(ls_file) < 5) return(NULL)

  ls_stat_sig <- list()
  for (f_name in ls_file) {
    file_path <- file.path(dir_path, f_name)
    if (!checkmate::test_file_exists(file_path)) next

    tab_ <- tryCatch(data.table::as.data.table(read_file_fun(file_path)),
                     error = function(e) {
                       message("Could not read file `", f_name, "`: ", conditionMessage(e))
                     })
    if (!NROW(tab_)) next
    if (!checkmate::test_names(names(tab_), must.include = c("rho", "q_value"))) next
    # order table
    tab_$abs_rho <- abs(tab_$rho)
    tab_ <- data.table::setorderv(tab_,
                                  cols = c("q_value", "abs_rho"), order = c(1L, -1L))[, abs_rho := NULL]
    if (!as_list) tab_[["src"]] <- f_name
    # subset of stat sig
    tab_subset <- tab_[q_value < alpha, ]
    tab_subset <- tab_subset[seq_len(min(NROW(tab_subset), n_stat_sig_row)), ]

    ls_stat_sig[[f_name]] <- tab_subset
  }

  if (as_list) {
    ls_stat_sig
  } else {
    data.table::rbindlist(ls_stat_sig)
  }
}


#' Tables describing how the results of a gDR object were produced
#'
#' Builds the tables shown in the "How These Numbers Were Produced" section of
#' the processing report from the provenance that gDR records in each
#' experiment (see \code{\link[gDRutils]{get_SE_provenance}}): one row per fit,
#' with the function, its version, its solver, its settings and the model, and
#' one row per processing step, described in a sentence.
#'
#' @param x \code{MultiAssayExperiment} or \code{SummarizedExperiment}.
#'
#' @return A list with two \code{data.table}s:
#' \itemize{
#'   \item \code{fits}: one row per fit, with columns \code{assay},
#'     \code{fit_source}, \code{fit_id}, \code{fn}, \code{solver},
#'     \code{settings} and \code{model}. \code{fit_id} is the value in the
#'     \code{fit_id} column of the assay rows the fit produced; a fit recorded
#'     without one (older objects, curves delivered by PRISM) shows its
#'     \code{fit_source}. \code{solver} is empty when no solver was recorded.
#'   \item \code{steps}: one row per processing step, with columns \code{step}
#'     and \code{description}.
#' }
#' For a \code{MultiAssayExperiment}, both tables start with an
#' \code{experiment} column naming the experiment of each row; a
#' \code{SummarizedExperiment} is a single experiment, so it has no such column.
#'
#' Both tables are empty for objects without provenance.
#'
#' @examples
#' mae <- gDRutils::get_synthetic_data("small")
#' tables <- get_provenance_tables(mae)
#' tables$fits
#'
#' @keywords internal
#'
#' @author Bartosz Czech \email{czech.bartosz@@external.gene.com}
#'
#' @export
get_provenance_tables <- function(x) {
  checkmate::assert_multi_class(x, c("MultiAssayExperiment", "SummarizedExperiment"))
  is_mae <- inherits(x, "MultiAssayExperiment")
  ses <- if (is_mae) {
    stats::setNames(lapply(names(x), function(nm) x[[nm]]), names(x))
  } else {
    list(x)
  }

  fits <- data.table::rbindlist(lapply(seq_along(ses), function(i) {
    dt <- gDRutils::summarize_fit_provenance(ses[[i]])
    if (NROW(dt) == 0L) return(NULL)
    data.table::data.table(
      experiment = if (is_mae) names(ses)[i] else NA_character_,
      assay = dt$assay,
      fit_source = dt$fit_source,
      fit_id = dt$fit_id,
      fn = dt$fn,
      solver = ifelse(is.na(dt$solver), "", dt$solver),
      settings = dt$fit_args,
      model = dt$model
    )
  }))
  if (NROW(fits) == 0L) {
    fits <- data.table::data.table(
      experiment = character(0), assay = character(0), fit_source = character(0),
      fit_id = character(0), fn = character(0), solver = character(0),
      settings = character(0), model = character(0)
    )
  }

  steps <- data.table::rbindlist(lapply(seq_along(ses), function(i) {
    prov_steps <- gDRutils::get_SE_provenance(ses[[i]])$steps
    if (length(prov_steps) == 0L) return(NULL)
    data.table::data.table(
      experiment = if (is_mae) names(ses)[i] else NA_character_,
      step = names(prov_steps),
      description = vapply(names(prov_steps), function(step) {
        .describe_provenance_step(step, prov_steps[[step]])
      }, character(1), USE.NAMES = FALSE)
    )
  }))
  if (NROW(steps) == 0L) {
    steps <- data.table::data.table(
      experiment = character(0), step = character(0), description = character(0)
    )
  }

  if (!is_mae) {
    data.table::set(fits, j = "experiment", value = NULL)
    data.table::set(steps, j = "experiment", value = NULL)
  }
  list(fits = fits, steps = steps)
}


#' Describe one recorded processing step in a sentence
#'
#' Steps recorded by gDRimport and gDRcore (\code{"import"}, \code{"create"},
#' \code{"normalize"}, \code{"average"}, \code{"growth_rates"}) have their own
#' description; any other step lists its settings.
#'
#' @param step string; name of the step.
#' @param entry list; the step entry from \code{provenance$steps}, with
#'   \code{settings} and, for some steps, \code{functions}.
#'
#' @return A string.
#'
#' @keywords internal
.describe_provenance_step <- function(step, entry) {
  checkmate::assert_string(step)
  checkmate::assert_list(entry)
  s <- entry$settings
  parts <- switch(
    step,
    import = .describe_import(s),
    create = c(
      if (!is.null(s$readout)) sprintf("Readout: %s.", s$readout),
      .describe_masked(s$masked)
    ),
    normalize = c(
      if (!is.null(s$method)) sprintf("%s.", s$method),
      if (!is.null(s$n_without_time0) && s$n_without_time0 > 0L) {
        sprintf("%d wells had no time 0 readout.", s$n_without_time0)
      },
      .describe_gr(s$gr),
      .describe_fn_sentence("Controls averaged with", entry$functions$control_mean_fxn)
    ),
    average = c(
      if (length(s$series_identifiers) > 0L) {
        sprintf("Replicates averaged per %s.", toString(s$series_identifiers))
      }
    ),
    growth_rates = c(
      .describe_fn_sentence("Growth rate per well and window:", entry$functions$rate_fn),
      if (length(s$periods) > 0L) {
        sprintf("Periods (hours): %s.", toString(vapply(names(s$periods), function(p) {
          sprintf("%s = [%s, %s)", p, s$periods[[p]][1L], s$periods[[p]][2L])
        }, character(1))))
      },
      if (length(s$normalization_map) > 0L) {
        sprintf("Normalized to: %s.", toString(sprintf("%s -> %s", names(s$normalization_map),
                                                       s$normalization_map)))
      }
    ),
    NULL
  )
  if (length(parts) == 0L) parts <- .describe_settings(s)
  paste(parts, collapse = " ")
}


#' Describe the import step recorded by gDRimport
#'
#' @param settings list; the record that gDRimport attaches to the loaded data
#'   (see \code{gDRimport::get_import_provenance}): \code{gDRimport} (version),
#'   \code{instrument} or, for PRISM data, \code{source$format}, \code{files}
#'   (a table with a \code{role} column) and \code{corrections}, including
#'   \code{plates_without_barcode}.
#'
#' @return A character vector of sentences, or \code{NULL} when
#'   \code{settings} is \code{NULL}.
#'
#' @keywords internal
.describe_import <- function(settings) {
  checkmate::assert_list(settings, null.ok = TRUE)
  if (is.null(settings)) return(NULL)
  files <- settings$files
  out <- if (NROW(files) > 0L) {
    roles <- table(factor(files$role, levels = unique(files$role)))
    sprintf("%d input %s (%s)", NROW(files), if (NROW(files) == 1L) "file" else "files",
            toString(sprintf("%d %s", roles, names(roles))))
  } else {
    "No input files recorded"
  }
  reader <- if (!is.null(settings$instrument)) settings$instrument else settings$source$format
  if (!is.null(reader)) out <- sprintf("%s read with %s", out, reader)
  if (!is.null(settings$gDRimport)) out <- sprintf("%s, gDRimport %s", out, settings$gDRimport)

  corrections <- settings$corrections
  c(
    paste0(out, "."),
    if (!is.null(corrections$untreated_tags_standardized)) {
      sprintf("%d untreated tags rewritten as the standard tag.",
              corrections$untreated_tags_standardized)
    },
    if (!is.null(corrections$cells_filled_with_zero)) {
      sprintf("%d empty plate cells filled with 0.", corrections$cells_filled_with_zero)
    },
    if (length(corrections$template_sheets_renamed) > 0L) {
      sprintf("Template sheets renamed: %s.", toString(corrections$template_sheets_renamed))
    },
    .describe_plates_without_barcode(corrections$plates_without_barcode)
  )
}


#' Describe the plates read without a barcode
#'
#' @param plates table recorded by gDRimport in \code{corrections$plates_without_barcode}:
#'   one row per plate, with \code{file}, \code{plate} and \code{used}, the barcode the
#'   plate was imported under (\code{NA} when it was skipped); or \code{NULL}.
#'
#' @return A character vector with a sentence for the plates imported under another
#'   barcode and one for the skipped plates, or \code{NULL} when \code{plates} is
#'   empty.
#'
#' @keywords internal
.describe_plates_without_barcode <- function(plates) {
  if (is.null(plates)) return(NULL)
  checkmate::assert_class(plates, "data.frame")
  if (NROW(plates) == 0L) return(NULL)
  checkmate::assert_names(names(plates), must.include = c("file", "plate", "used"))
  n_plates <- function(n) if (n == 1L) "1 plate" else sprintf("%d plates", n)
  skipped <- is.na(plates$used) | !nzchar(plates$used)
  c(
    if (any(!skipped)) {
      sprintf("%s without a barcode in the plate header imported as: %s.", n_plates(sum(!skipped)),
              toString(sprintf("%s (%s, plate %s)", plates$used[!skipped], plates$file[!skipped],
                               plates$plate[!skipped])))
    },
    if (any(skipped)) {
      sprintf("%s without a barcode skipped: %s.", n_plates(sum(skipped)),
              toString(sprintf("%s, plate %s", plates$file[skipped], plates$plate[skipped])))
    }
  )
}


#' Describe the masked wells removed when the SE was created
#'
#' @param masked list with \code{n_wells} and, when known, \code{n_pairs}
#'   (drug x cell line pairs affected) and \code{n_flag_missing} (masked wells
#'   without a masked flag), or \code{NULL}.
#'
#' @return A string, or \code{NULL} when \code{masked} is \code{NULL}.
#'
#' @keywords internal
.describe_masked <- function(masked) {
  checkmate::assert_list(masked, null.ok = TRUE)
  if (is.null(masked)) return(NULL)
  checkmate::assert_count(masked$n_wells)
  if (masked$n_wells == 0L) return("No masked wells were removed.")
  out <- sprintf("%d masked wells were removed", masked$n_wells)
  if (!is.null(masked$n_pairs)) out <- sprintf("%s (%d drug x cell line pairs)", out, masked$n_pairs)
  out <- paste0(out, ".")
  if (!is.null(masked$n_flag_missing)) {
    out <- sprintf("%s %d of them had no masked flag.", out, masked$n_flag_missing)
  }
  out
}


#' Describe how GR values were computed in normalization
#'
#' @param gr list with \code{n_pairs}, a named vector counting the drug x cell
#'   line pairs per GR method (\code{day0}, \code{ref_div_time}, \code{none}),
#'   and optionally \code{no_gr_cell_lines}; or \code{NULL}.
#'
#' @return A string, or \code{NULL} when \code{gr} is \code{NULL}.
#'
#' @keywords internal
.describe_gr <- function(gr) {
  checkmate::assert_list(gr, null.ok = TRUE)
  if (is.null(gr)) return(NULL)
  n <- gr$n_pairs
  checkmate::assert_names(names(n), must.include = c("day0", "ref_div_time", "none"))
  out <- sprintf(
    paste(
      "GR values: from day 0 readouts for %d drug x cell line pairs,",
      "from the reference division time for %d, not computed for %d."
    ),
    n[["day0"]], n[["ref_div_time"]], n[["none"]]
  )
  if (length(gr$no_gr_cell_lines) > 0L) {
    out <- sprintf("%s No GR value for: %s.", out, toString(gr$no_gr_cell_lines))
  }
  out
}


#' Describe a recorded function in a sentence
#'
#' Uses, in this order, the description set with
#' \code{gDRutils::set_fit_fn_info}, the one-line source of a function written
#' inline, or the package, name and version of the function.
#'
#' @param lead string; the start of the sentence.
#' @param fn list; a function record from \code{provenance$steps}, or
#'   \code{NULL}.
#'
#' @return A string, or \code{NULL} when \code{fn} is \code{NULL}.
#'
#' @keywords internal
.describe_fn_sentence <- function(lead, fn) {
  checkmate::assert_string(lead)
  checkmate::assert_list(fn, null.ok = TRUE)
  if (is.null(fn)) return(NULL)
  what <- if (!is.null(fn$info$description)) {
    fn$info$description
  } else if (!is.null(fn$source)) {
    # one line of code, without the function header and the braces around the body
    code <- trimws(gsub("\\s+", " ", sub("^function \\([^)]*\\)\\s*", "", fn$source)))
    trimws(sub("^\\{(.*)\\}$", "\\1", code))
  } else {
    sprintf("%s::%s (%s)", fn$package, fn$name, fn$version)
  }
  sprintf("%s %s", lead, sub("\\.?$", ".", what))
}


#' List the settings of a step without a dedicated description
#'
#' @param settings list of settings, or \code{NULL}.
#'
#' @return A string, cut at 300 characters.
#'
#' @keywords internal
.describe_settings <- function(settings) {
  checkmate::assert_list(settings, null.ok = TRUE)
  if (length(settings) == 0L) return("No settings recorded.")
  text <- toString(vapply(names(settings), function(nm) {
    sprintf("%s = %s", nm, deparse1(settings[[nm]], width.cutoff = 60L))
  }, character(1)))
  if (nchar(text) > 300L) text <- paste0(substr(text, 1L, 297L), "...")
  sprintf("Settings: %s.", text)
}
