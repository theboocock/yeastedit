#' Path to cached CRISPR tool scores.
#'
#' @param path  Path to the CSV file.
#' @return Character string path.
crispr_tool_scores_path <- function(path = ye_cache("crispr_tool_scores.csv")) {
  path
}

#' Load cached CRISPR tool on-target scores.
#'
#' If the file does not exist, prompts the user to run the tool script.
#'
#' @param path      Path to the CSV file.
#' @param required  If TRUE, stops with an error if file is missing.
#' @return Data frame of scores, or NULL if missing and not required.
load_crispr_tool_scores <- function(path = crispr_tool_scores_path(), required = TRUE) {
  if (!file.exists(path)) {
    if (!required) {
      return(NULL)
    }
    stop("CRISPR tool scores not found at '", path,
         "' \u2014 run tools/crispr_tool_scores/01_build_scores.R first")
  }
  readr::read_csv(path, show_col_types = FALSE)
}

#' Save CRISPR tool scores to cache.
#'
#' @param scores_df Data frame of scores to save.
#' @param path      Path to the CSV file.
#' @return Invisible character string path.
save_crispr_tool_scores <- function(scores_df, path = crispr_tool_scores_path()) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(scores_df, path)
  invisible(path)
}
