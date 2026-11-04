## Editing-window base counting.
##
## Moved here from yeastannot/R/ref_variant_utils.R on 2026-10-21. It counts C
## bases, which is CBE chemistry: an ABE would want A, a prime editor would not
## ask the question at all. It was the last editing-specific function left in the
## annotation package, and with yeastedit in existence it has somewhere to live.
##
## The generalisation is obvious and deliberately not done yet, because the only
## caller (callset_cbe_export_table.R) passes the CBE defaults and changing the
## signature would move numbers:
##   count_editable_bases(guide, base = "C", start_pos = 1, end_pos = 11)

#' Count C bases in the editing window of each guide.
#'
#' @param guide      Character vector of guide sequences
#' @param start_pos  Start of editing window (1-based, default 1)
#' @param end_pos    End of editing window (default 11)
#' @return Integer vector of C counts within the window.
count_cs_in_expand_editing_window <- function(guide, start_pos = 1, end_pos = 11) {
  windows <- substr(guide, start_pos, end_pos)
  lengths(regmatches(windows, gregexpr("C", windows, fixed = TRUE)))
}
