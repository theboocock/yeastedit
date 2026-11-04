#' Load guide-level RNAfold scores.
load_rnafold_guide <- function(
  path = "results/rnafold_guide/rnafold_guide_scores.tsv",
  required = FALSE
) {
  if (!file.exists(path)) {
    if (!required) {
      return(NULL)
    }
    stop("Guide RNAfold scores not found at: ", path)
  }
  readr::read_tsv(path, show_col_types = FALSE)
}
