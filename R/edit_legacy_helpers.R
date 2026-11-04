## Helpers that stayed in 2025_jan when the package was split, and are called
## from here.
##
## stack_fill() came from utils.R, which is otherwise screen-side; the other
## three and .LONG_TABLE_NAMES came from cache.R, of which only is_cache_stale()
## moved to yeastannot. All four are called from inside function bodies, so
## load_all() reported both packages healthy and the first sign of trouble was a
## "could not find function" partway into a build.
##
## Found by scanning for every symbol the new packages call that is defined only
## in the source repo, rather than one crash at a time.

stack_fill <- function(df1, df2, keep_extra = FALSE,
                       factor_mode = c("match_df1", "union")) {
  stopifnot(is.data.frame(df1), is.data.frame(df2))
  factor_mode <- match.arg(factor_mode)

  # 1) Add any columns that exist in df1 but not in df2 (typed NAs)
  missing <- setdiff(names(df1), names(df2))
  if (length(missing)) {
    n <- nrow(df2)
    for (nm in missing) {
      x1 <- df1[[nm]]
      if (is.list(x1)) {
        df2[[nm]] <- rep(list(NA), n)
      } else if (is.factor(x1)) {
        df2[[nm]] <- factor(rep(NA_character_, n),
                            levels = levels(x1),
                            ordered = is.ordered(x1))
      } else if (inherits(x1, "Date")) {
        df2[[nm]] <- rep(as.Date(NA), n)
      } else if (inherits(x1, "POSIXct")) {
        df2[[nm]] <- as.POSIXct(rep(NA, n), tz = attr(x1, "tzone"))
      } else {
        # generic typed NA preserving storage mode (integer vs double, etc.)
        df2[[nm]] <- rep(x1[NA_integer_], n)
      }
    }
  }

  # 2) Optionally drop extra columns in df2
  if (!keep_extra) {
    df2 <- df2[, names(df1), drop = FALSE]
  } else {
    df2 <- df2[, unique(c(names(df1), names(df2))), drop = FALSE]
  }

  # 3) Reconcile common columns (factors, dates/times)
  common <- intersect(names(df1), names(df2))
  for (nm in common) {
    x1 <- df1[[nm]]
    x2 <- df2[[nm]]

    # Factor reconciliation
    if (is.factor(x1) || is.factor(x2)) {
      if (factor_mode == "match_df1" && is.factor(x1)) {
        # Coerce df2 to df1's levels/order; preserve 'ordered' flag from df1
        df2[[nm]] <- factor(as.character(x2),
                            levels = levels(x1),
                            ordered = is.ordered(x1))
        # ensure df1 keeps its ordered flag (no-op if already factor)
        if (!is.factor(x1)) {
          df1[[nm]] <- factor(as.character(x1),
                              levels = levels(x1),
                              ordered = is.ordered(x1))
        }
      } else if (factor_mode == "union") {
        lev1 <- if (is.factor(x1)) levels(x1) else unique(as.character(x1))
        lev2 <- if (is.factor(x2)) levels(x2) else unique(as.character(x2))
        levs <- unique(c(lev1, setdiff(lev2, lev1)))  # df1 order, then new from df2
        ord  <- is.ordered(x1)                        # keep df1's ordered flag
        df1[[nm]] <- factor(as.character(x1), levels = levs, ordered = ord)
        df2[[nm]] <- factor(as.character(x2), levels = levs, ordered = ord)
      } else if (factor_mode == "match_df1" && !is.factor(x1) && is.factor(x2)) {
        # df1 not factor but df2 is: drop factor in df2 to character to match df1
        df2[[nm]] <- as.character(x2)
      }
    }

    # Light-touch date/time alignment
    if (inherits(x1, "Date") && !inherits(x2, "Date")) {
      df2[[nm]] <- as.Date(x2)
    } else if (inherits(x1, "POSIXct") && !inherits(x2, "POSIXct")) {
      df2[[nm]] <- as.POSIXct(x2, tz = attr(x1, "tzone"))
    }
  }

  out <- rbind(df1, df2[, names(df1), drop = FALSE])
  rownames(out) <- NULL
  out
}

.LONG_TABLE_NAMES <- c("esm_long", "hvm_long", "tfbs_long", "psites_long",
                       "sift_long", "exp_long", "mod_long", "interpro_long",
                       "foldx_long", "rsa_long", "noncoding_targets_long",
                       "yeast_aln_long")

save_long_tables <- function(cbe_data_annot_id, force = FALSE) {
  base_path <- ye_cache("annotation_base.qs")
  for (nm in .LONG_TABLE_NAMES) {
    x <- cbe_data_annot_id[[nm]]
    if (!is.null(x)) {
      path <- file.path(ye_cache_dir(), paste0(nm, ".qs"))
      if (!force && !is_cache_stale(path, base_path)) {
        message("Long table up to date, skipping: ", nm)
        next
      }
      qs2::qs_save(x, path)
      message("Saved ", nm, " to: ", path)
    }
  }
}

load_long_tables <- function(cbe_data_annot_id) {
  for (nm in .LONG_TABLE_NAMES) {
    path <- file.path(ye_cache_dir(), paste0(nm, ".qs"))
    if (file.exists(path)) {
      cbe_data_annot_id[[nm]] <- qs2::qs_read(path)
    }
  }
  cbe_data_annot_id
}

save_annotation_screens <- function(cbe_result) {
  if (!was_loaded_from_cache(cbe_result$esm_screen)) {
    save_esm_screen(cbe_result$esm_screen)
  }
  if (!was_loaded_from_cache(cbe_result$mutfunc_screen)) {
    save_mutfunc_screen(cbe_result$mutfunc_screen)
  }
  if (!was_loaded_from_cache(cbe_result$yeast_var_annot)) {
    save_yeast_variant_annotation_screen(cbe_result$yeast_var_annot)
  }
  if (!was_loaded_from_cache(cbe_result$human_yeast_variant_maps_screen)) {
    save_human_yeast_variant_maps_screen(cbe_result$human_yeast_variant_maps_screen)
  }
  if (!was_loaded_from_cache(cbe_result$provean_screen)) {
    save_provean_screen(cbe_result$provean_screen)
  }
  if (!was_loaded_from_cache(cbe_result$af_screen)) {
    save_yeast_af_screen(cbe_result$af_screen)
  }
  save_long_tables(cbe_result$cbe_data_annot_id)
}


## Called by save_annotation_screens() above. Missed on the first pass because
## moving a function means moving its callees too, not just the one definition.
was_loaded_from_cache <- function(x) {
  if (is.null(x)) {
    return(FALSE)
  }

  flag <- attr(x, "was_cached", exact = TRUE)
  if (!is.null(flag)) {
    return(isTRUE(flag))
  }

  if (is.list(x) && length(x) > 0L) {
    child_flags <- vapply(
      x,
      function(el) isTRUE(attr(el, "was_cached", exact = TRUE)),
      logical(1)
    )
    return(all(child_flags))
  }

  FALSE
}
