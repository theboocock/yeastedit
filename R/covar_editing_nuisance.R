## yeastedit/R/covar_editing_nuisance.R -- the editing-nuisance covariates.
##
## Unintended editing has two addresses and this file covers both: inside the targeted
## locus (bystander cytosines outside the canonical window, attach_tiered_burden_z) and
## elsewhere in the genome (off-target sites for the same guide, attach_offtarget_flags).
## Both return the augmented table plus the names of the columns they added, so a caller
## can assemble a covariate list without hard-coding names.
##
## Moved out of a manuscript tree in October 2026, where they had accumulated
## tree-relative default paths. Those defaults are gone: the caller passes the cache.

#' Attach the unified consequence-agnostic position-tiered edit-burden.
#'
#' Replaces the 16 consequence × tier bystander counts with a single
#' consequence-agnostic burden, tiered by editing sensitivity (from the
#' per-position empirical bystander correlations, R/annotation_bystander.R):
#'   burden_high      = C count at high-sensitivity off-window positions {10,16}
#'   burden_other     = C count at other elevated off-window positions {3,9,11,12}
#'   burden_outer     = C count at all remaining off-window positions (the rest)
#' This is meaningful for EVERY class including noncoding (where consequence-
#' typed bystanders are undefined), and the two views are near-equivalent for
#' coding. The stop-bystander term is intentionally dropped (rare, and an
#' efficiently co-edited stop reclassifies the variant as stop_gained). z_col
#' names keep the `_z` suffix and a `burden_` prefix so downstream auto-detection
#' (marginal-rate grids) finds them.
#' @export
attach_tiered_burden_z <- function(d) {
  ## OUT-OF-WINDOW editable-cytosine burden as THREE consequence-agnostic counts,
  ## tiered by editing sensitivity: high {10,16}, other {3,9,11,12}, and the rest
  ## (outer = every remaining off-window position). Each is a plain count of
  ## editable Cs at those positions. The canonical window count (== bases.edited)
  ## is added separately by the caller via bases_edited_col, so it is excluded
  ## here (carrying it too was a perfectly-collinear duplicate).
  need <- c("c_at_10", "c_at_16", "c_at_3", "c_at_9", "c_at_11", "c_at_12")
  out_cols <- grep("_count_outer$", names(d), value = TRUE)
  if (!all(need %in% names(d)) || !length(out_cols))
    stop("attach_tiered_burden_z: missing tiered-burden source columns (",
         paste(c(setdiff(need, names(d)), if (!length(out_cols)) "*_count_outer"), collapse = ", "),
         "). All three tiers (high/other/outer) are required.")
  z <- function(v) { v[is.na(v)] <- 0; s <- stats::sd(v); if (is.finite(s) && s > 0) (v - mean(v)) / s else 0 }
  d$burden_high_z  <- z(d$c_at_10 + d$c_at_16)                        # Cs at {10,16}
  d$burden_other_z <- z(d$c_at_3 + d$c_at_9 + d$c_at_11 + d$c_at_12)  # Cs at {3,9,11,12}
  ## "the rest": editable Cs at every remaining off-window position, summed
  ## consequence-agnostically over the per-class outer bystander counts.
  d$burden_outer_z <- z(rowSums(as.data.frame(d)[, out_cols, drop = FALSE], na.rm = TRUE))
  list(d = d, z_cols = c("burden_high_z", "burden_other_z", "burden_outer_z"))
}

#' Attach genome-wide off-target load as two flags.
#'
#' Companion to `attach_tiered_burden_z`: that covers unintended editing
#' INSIDE the targeted locus, this covers unintended editing ELSEWHERE in
#' the genome. Two stringencies, both genome-wide:
#'   ot_strict = a perfect seed+PAM match exists at another site
#'               (`guidePAM12PMcount` > 1)
#'   ot_loose  = >= 1 site within <= 3 total mismatches carrying a valid
#'               NGG/NAG PAM (`n_near_le3` > 0, from the cached scan)
#' Left on the 0/1 scale rather than standardised, so a coefficient reads
#' directly as the effect of having an off-target site. Names therefore do
#' NOT take the `_z` suffix, and callers must add `flag_cols` to the
#' covariate list explicitly rather than relying on `_z` auto-detection.
#'
#' Off-target is not expected to act as a confounder: measured per class its
#' association with depletion is at or below unity, and it adds nothing on
#' top of the tiered burden. It is carried so the adjusted covariate set is
#' uniform and the caveat does not have to be made.
#'
#' A missing source column or cache yields a constant 0 flag with a warning
#' rather than an error, so a caller working on a subset without off-target
#' annotation still runs; drop constant flags before fitting.
#'
#' @param d data.frame with `guide` and `guidePAM12PMcount`.
#' @param cache path to the cached genome-wide loose scan, a qs2 file with
#'   columns `guide` and `n_near_le3`. Required: there is no default, because
#'   where the scan is cached is the caller's business, and a wrong default that
#'   silently misses is the exact failure documented below.
#' @return list with `d` (augmented) and `flag_cols`.
#' @export
## A MISSING CACHE IS FATAL, and that is the whole point of this function's contract.
## An earlier version warned and set ot_loose = 0. When the cache was genuinely absent
## every covariate-adjusted fit quietly lost a term and still wrote a green result:
## p came out 1.83e-50 where it should have been 1.64e-50, with every raw statistic
## matching exactly, so nothing downstream looked wrong. A warning cannot carry that.
attach_offtarget_flags <- function(d, cache) {
  if (!file.exists(cache))
    stop("attach_offtarget_flags: missing off-target cache: ", cache, call. = FALSE)
  if (!"guidePAM12PMcount" %in% names(d)) {
    warning("attach_offtarget_flags: guidePAM12PMcount absent, ot_strict = 0")
    d$ot_strict <- 0L
  } else {
    d$ot_strict <- as.integer(!is.na(d$guidePAM12PMcount) & d$guidePAM12PMcount > 1)
  }
  ## The !file.exists(cache) half of this test is gone -- it is checked above now, and
  ## fatally. A table with no `guide` column genuinely has nothing to join on, so that
  ## case stays a warning.
  if (!"guide" %in% names(d)) {
    warning("attach_offtarget_flags: no `guide` column to join ", cache, " on, ot_loose = 0")
    d$ot_loose <- 0L
  } else {
    ot <- data.table::as.data.table(qs2::qs_read(cache))
    d$ot_loose <- as.integer(d$guide %in% ot[!is.na(n_near_le3) & n_near_le3 > 0, guide])
  }
  list(d = d, flag_cols = c("ot_strict", "ot_loose"))
}
