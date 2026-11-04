#' Load a small ABE design reference from the shared BE array object.
#'
#' This loader is intentionally separate from the working CBE export pipeline.
#' The CBE full export remains sourced from \code{data/CBE_GUIDES/CBE_filtered.qs};
#' this object is for ABE experiment exploration using ABE-relevant rows from the
#' physical array design.
#'
#' By default the reference contains ABE randomer/control rows only. If
#' \code{include_targeting = TRUE}, ABE coding and non-coding targeting rows are
#' included and re-annotated with \code{annotated_be_coding()} using the same
#' concrete-variant consequence machinery as CBE.
#'
#' @param array_path Shared array object containing ABE branches.
#' @param twist_path Twist order table used to keep rows present on the array.
#' @param cache_path Cache path for the ABE design reference container.
#' @param include_targeting Include \code{ABE$c.edits} and
#'   \code{ABE$nc.edits}. Defaults to \code{FALSE}.
#' @param include_randomers Include \code{ABE.rndmer} rows. Defaults to
#'   \code{TRUE}.
#' @param include_rguides Include shared random guide controls, when present.
#' @param use_cache Return a fresh cache if available.
#' @param force_rebuild Ignore the cache and rebuild.
#' @return A list with \code{$df} and \code{$metadata}.
load_abe_design_reference <- function(
  array_path = file.path("data", "arrays", "BE_array_101624.qs"),
  twist_path = "data/twist_order_oct18.tsv",
  cache_path = ye_cache("abe_design_reference.qs"),
  include_targeting = FALSE,
  include_randomers = TRUE,
  include_rguides = TRUE,
  use_cache = TRUE,
  force_rebuild = FALSE
) {
  if (isTRUE(use_cache) && !isTRUE(force_rebuild) &&
      !is_cache_stale(cache_path, array_path) &&
      !is_cache_stale(cache_path, twist_path)) {
    message("Loading ABE design reference cache: ", cache_path)
    return(qs2::qs_read(cache_path))
  }

  array_obj <- qs2::qs_read(array_path, nthreads = 4)
  twist_order <- readr::read_tsv(twist_path, show_col_types = FALSE)
  on_array_guides <- unique(as.character(twist_order$name))

  parts <- list()

  if (isTRUE(include_targeting)) {
    parts$abe_coding <- extract_array_design_rows(
      array_obj,
      branch = c("ABE", "c.edits"),
      editor = "ABE",
      design_group = "targeting",
      variant_type = "coding",
      on_array_guides = on_array_guides
    )
    parts$abe_noncoding <- extract_array_design_rows(
      array_obj,
      branch = c("ABE", "nc.edits"),
      editor = "ABE",
      design_group = "targeting",
      variant_type = "noncoding",
      on_array_guides = on_array_guides,
      default_consequence = "noncoding"
    )
  }

  if (isTRUE(include_randomers)) {
    parts$abe_randomers <- extract_editor_randomer_rows(
      array_obj,
      editor = "ABE",
      on_array_guides = on_array_guides
    )
  }

  if (isTRUE(include_rguides)) {
    parts$rguides <- extract_shared_rguide_rows(
      array_obj,
      editor = "ABE",
      on_array_guides = on_array_guides
    )
  }

  ref_df <- stack_design_parts(parts)
  if (is.null(ref_df) || nrow(ref_df) == 0L) {
    stop("No ABE design-reference rows were found in: ", array_path)
  }

  ref_df <- normalize_abe_design_reference(ref_df, array_path = array_path)

  if (isTRUE(include_targeting)) {
    annot_rows <- !ref_df$variant_type %in% "control"
    if (any(annot_rows)) {
      annotated <- canonicalize_otable_coding_annotations(ref_df[annot_rows, , drop = FALSE])
      control_rows <- ref_df[!annot_rows, , drop = FALSE]
      ref_df <- if (nrow(control_rows) > 0L) {
        stack_fill(annotated, control_rows, keep_extra = TRUE, factor_mode = "union")
      } else {
        annotated
      }
      ref_df <- canonicalize_aat_annotation_schema(ref_df)
    }
  }

  out <- list(
    df = ref_df,
    metadata = list(
      source = "abe_design_reference",
      array_path = array_path,
      twist_path = twist_path,
      include_targeting = include_targeting,
      include_randomers = include_randomers,
      include_rguides = include_rguides
    )
  )

  if (isTRUE(use_cache)) {
    dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
    qs2::qs_save(out, cache_path)
    message("Saved ABE design reference cache: ", cache_path)
  }

  out
}

extract_editor_randomer_rows <- function(array_obj, editor, on_array_guides = NULL) {
  randomer_name <- paste0(editor, ".rndmer")
  if (!randomer_name %in% names(array_obj)) {
    return(NULL)
  }

  randomer_obj <- array_obj[[randomer_name]]
  row_name <- if ("nc.edits" %in% names(randomer_obj) &&
                 !is.null(randomer_obj$nc.edits)) {
    "nc.edits"
  } else if ("nc" %in% names(randomer_obj) && !is.null(randomer_obj$nc)) {
    "nc"
  } else {
    return(NULL)
  }

  rows <- normalize_array_branch_frame(randomer_obj[[row_name]])
  rows <- filter_design_rows_to_guides(rows, on_array_guides)
  if (is.null(rows) || nrow(rows) == 0L) {
    return(NULL)
  }

  rows$editor <- editor
  rows$design_group <- "randomer"
  rows$variant_type <- "control"
  rows$CONSEQUENCE <- "randomer"
  rows$is_rguide <- FALSE
  rows
}

extract_shared_rguide_rows <- function(array_obj, editor = NA_character_, on_array_guides = NULL) {
  if (!"rguides" %in% names(array_obj) || is.null(array_obj$rguides$rguides)) {
    return(NULL)
  }

  rg <- array_obj$rguides$rguides
  if (is.character(rg)) {
    rows <- data.frame(guide = rg, stringsAsFactors = FALSE)
  } else {
    rows <- normalize_array_branch_frame(rg)
    if (!"guide" %in% names(rows) && "name" %in% names(rows)) {
      rows$guide <- rows$name
    }
  }

  rows <- filter_design_rows_to_guides(rows, on_array_guides)
  if (is.null(rows) || nrow(rows) == 0L) {
    return(NULL)
  }

  rows$editor <- editor
  rows$design_group <- "rguide"
  rows$variant_type <- "control"
  rows$CONSEQUENCE <- "random_guide"
  rows$is_rguide <- TRUE
  if (!"gUID" %in% names(rows)) {
    rows$gUID <- paste0("rguide_", rows$guide)
  }
  rows
}

extract_array_design_rows <- function(array_obj,
                                      branch,
                                      editor,
                                      design_group,
                                      variant_type,
                                      on_array_guides = NULL,
                                      default_consequence = NULL) {
  x <- array_obj
  for (nm in branch) {
    if (!is.list(x) || !nm %in% names(x) || is.null(x[[nm]])) {
      return(NULL)
    }
    x <- x[[nm]]
  }

  rows <- normalize_array_branch_frame(x)
  rows <- filter_design_rows_to_guides(rows, on_array_guides)
  if (is.null(rows) || nrow(rows) == 0L) {
    return(NULL)
  }

  rows$editor <- editor
  rows$design_group <- design_group
  rows$variant_type <- variant_type
  rows$is_rguide <- FALSE
  if (!is.null(default_consequence)) {
    missing_consequence <- !"CONSEQUENCE" %in% names(rows) |
      is.na(rows$CONSEQUENCE) | rows$CONSEQUENCE == ""
    if (!"CONSEQUENCE" %in% names(rows)) {
      rows$CONSEQUENCE <- default_consequence
    } else {
      rows$CONSEQUENCE[missing_consequence] <- default_consequence
    }
  }
  rows
}

normalize_array_branch_frame <- function(x) {
  source_names <- names(x)
  if (is.null(source_names)) {
    source_names <- colnames(x)
  }
  if (length(source_names) > 1L) {
    cols <- list()
    for (i in seq_along(source_names)) {
      col <- tryCatch(x[[i]], error = function(e) NULL)
      col <- normalize_array_design_column(col, source_names[i])
      if (!is.null(col)) {
        cols[[source_names[i]]] <- col
      }
    }
    rows <- as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    rows <- as.data.frame(x)
  }

  if (ncol(rows) == 0L) {
    return(rows)
  }

  first_col <- rows[[1]]
  first_name <- names(rows)[1]
  drop_first <- first_name %in% c("X", "ranges", "range", "gr") ||
    inherits(first_col, "GRanges") ||
    inherits(first_col, "GenomicRanges")
  if (isTRUE(drop_first) && ncol(rows) > 1L) {
    rows <- rows[, -1, drop = FALSE]
  }

  rows
}

normalize_array_design_column <- function(col, name) {
  if (is.null(col)) {
    return(NULL)
  }
  if (name %in% c("X", "ranges", "range", "gr") ||
      inherits(col, "GRanges") ||
      inherits(col, "GenomicRanges")) {
    return(NULL)
  }
  if (inherits(col, "XStringSet") ||
      inherits(col, "DNAStringSet") ||
      inherits(col, "BStringSet")) {
    return(as.character(col))
  }
  if (is.factor(col) || is.atomic(col)) {
    return(col)
  }
  if (is.list(col)) {
    return(I(as.list(col)))
  }

  out <- tryCatch(as.vector(col), error = function(e) col)
  if (is.atomic(out)) {
    return(out)
  }
  I(as.list(out))
}

filter_design_rows_to_guides <- function(rows, guides = NULL) {
  if (is.null(rows) || nrow(rows) == 0L || is.null(guides)) {
    return(rows)
  }
  if (!"guide" %in% names(rows)) {
    return(rows)
  }
  rows[rows$guide %in% guides, , drop = FALSE]
}

stack_design_parts <- function(parts) {
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0L, parts)
  if (length(parts) == 0L) {
    return(NULL)
  }

  out <- parts[[1]]
  if (length(parts) > 1L) {
    for (i in seq.int(2L, length(parts))) {
      out <- stack_fill(out, parts[[i]], keep_extra = TRUE, factor_mode = "union")
    }
  }
  out
}

normalize_abe_design_reference <- function(df, array_path) {
  df$design_source <- basename(array_path)
  if (!"editor" %in% names(df)) {
    df$editor <- "ABE"
  }
  if (!"is_rguide" %in% names(df)) {
    df$is_rguide <- FALSE
  }
  if (!"variant_type" %in% names(df)) {
    df$variant_type <- NA_character_
  }
  if (!"CONSEQUENCE" %in% names(df)) {
    df$CONSEQUENCE <- NA_character_
  }

  df <- normalize_chr_pos_from_gedit(df)
  df <- canonicalize_aat_annotation_schema(df)

  if ("guide" %in% names(df)) {
    df <- dplyr::distinct(df, editor, design_group, guide, .keep_all = TRUE)
  }

  df
}
