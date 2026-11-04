load_forecast_be <- function(path = "data/forecast_be/forecast_be_scores_cbe.csv") {
  if (!file.exists(path)) {
    message("FORECasT-BE scores not found at: ", path)
    message("Run tools/forecast_be/01_export_guides.R then tools/forecast_be/02_run_forecast_be.sh")
    return(NULL)
  }
  scores <- readr::read_csv(path, show_col_types = FALSE)
  message("Loaded FORECasT-BE scores: ", nrow(scores), " guides from ", path)
  scores
}
