#' Extract a plain data frame from an array-design DataFrame.
array_design_columns_to_df <- function(x, cols) {
  cols <- intersect(cols, names(x))
  out <- lapply(cols, function(col) {
    val <- x[[col]]
    if (inherits(val, "DNAStringSet") || inherits(val, "BStringSet")) {
      return(as.character(val))
    }
    as.vector(val)
  })
  names(out) <- cols
  as.data.frame(out, stringsAsFactors = FALSE)
}

compute_g30_from_rep_template <- function(rep_temp_ref, gUID) {
  strand <- vapply(strsplit(as.character(gUID), "_", fixed = TRUE), utils::tail, character(1), n = 1)
  rep_temp_ref <- as.character(rep_temp_ref)
  out <- rep(NA_character_, length(rep_temp_ref))

  plus <- strand == "+"
  out[plus] <- substr(rep_temp_ref[plus], 21L, 50L)

  minus <- strand == "-"
  if (any(minus)) {
    out[minus] <- as.character(suppressWarnings(
      Biostrings::reverseComplement(Biostrings::DNAStringSet(rep_temp_ref[minus]))
    ))
    out[minus] <- substr(out[minus], 22L, 51L)
  }

  out
}

load_editor_randomer_guide_rows <- function(
  editor,
  array_path = file.path("data", "arrays", "BE_array_101624.qs"),
  twist_path = "data/twist_order_oct18.tsv"
) {
  array_obj <- qs2::qs_read(array_path, nthreads = 4)
  randomer_name <- paste0(editor, ".rndmer")
  if (!randomer_name %in% names(array_obj)) {
    return(NULL)
  }

  randomer_obj <- array_obj[[randomer_name]]
  rows <- if ("nc.edits" %in% names(randomer_obj) && !is.null(randomer_obj$nc.edits)) {
    randomer_obj$nc.edits
  } else if ("nc" %in% names(randomer_obj) && !is.null(randomer_obj$nc)) {
    randomer_obj$nc
  } else {
    return(NULL)
  }

  df <- array_design_columns_to_df(
    rows,
    c("guide", "gUID", "guidePAM", "repTempRef", "g30", "bases.edited")
  )
  if (!"guide" %in% names(df)) {
    return(NULL)
  }

  twist_order <- readr::read_tsv(twist_path, show_col_types = FALSE)
  df <- df[df$guide %in% twist_order$name, , drop = FALSE]
  if (nrow(df) == 0L) {
    return(NULL)
  }

  if (!"g30" %in% names(df) && all(c("repTempRef", "gUID") %in% names(df))) {
    df$g30 <- compute_g30_from_rep_template(df$repTempRef, df$gUID)
  }

  df$editor <- editor
  df$design_group <- "randomer"
  df$variant_type <- "control"
  df$CONSEQUENCE <- "randomer"
  df$is_targeting_guide <- TRUE
  df
}

#' Return the guide universe used by guide-level annotation tools.
#'
#' This starts from the CBE full guide table and optionally adds editor-specific
#' randomer controls and shared rguides that are present on the physical array
#' but not in the CBE guide table.
load_guide_annotation_universe <- function(
  include_abe_randomers = TRUE,
  include_rguides = FALSE,
  array_path = file.path("data", "arrays", "BE_array_101624.qs"),
  twist_path = "data/twist_order_oct18.tsv",
  ...
) {
  guide_tbl <- load_full_guide_table(...)

  extras <- list()
  if (isTRUE(include_abe_randomers)) {
    extras$abe_randomers <- load_editor_randomer_guide_rows(
      editor = "ABE",
      array_path = array_path,
      twist_path = twist_path
    )
  }
  if (isTRUE(include_rguides)) {
    extras$rguides <- extract_shared_rguide_rows(
      qs2::qs_read(array_path, nthreads = 4),
      on_array_guides = unique(readr::read_tsv(twist_path, show_col_types = FALSE)$name)
    )
  }

  extras <- Filter(Negate(is.null), extras)
  if (length(extras) > 0L) {
    guide_tbl <- data.table::rbindlist(c(list(guide_tbl), extras), fill = TRUE)
  }

  guide_tbl |>
    dplyr::filter(!is.na(guide)) |>
    dplyr::distinct(guide, .keep_all = TRUE)
}
