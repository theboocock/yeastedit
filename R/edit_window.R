## Editing-window base counting.
##
## It counts C bases, which is CBE chemistry: an ABE would want A, a prime editor
## would not ask the question at all. That is why it lives here rather than in the
## annotation package.
##
## Generalising it to take the base as an argument is obvious and deliberately not
## done, because the only caller (callset_cbe_export_table.R) passes the CBE
## defaults and changing the signature would move numbers.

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
