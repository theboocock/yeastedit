load_ospred_scores <- function(path = ye_cache("ospred_scores.qs")) {
  if (!file.exists(path)) {
    return(NULL)
  }
  qs2::qs_read(path) %>%
    tibble::as_tibble() %>%
    dplyr::select(dplyr::any_of(c("guide", "OSpred"))) %>%
    dplyr::filter(!is.na(guide)) %>%
    dplyr::distinct()
}

load_ospred_model <- function(path = "data/ospred/llassoBE.RDS") {
  if (!file.exists(path)) {
    message("OSpred model not found at: ", path)
    return(NULL)
  }
  model <- readRDS(path)
  message("Loaded OSpred lasso model from ", path)
  model
}

#' Compute OSpred scores for a vector of guide sequences
#'
#' @param guides  Character vector of guide sequences.
#' @param model   Lasso model object from \code{load_ospred_model()}.
#' @return Numeric vector of OSpred scores (same length as \code{guides}).
compute_ospred <- function(guides, model) {
  feats <- featurization(guides, c("A", "T", "C", "G"),
                         seqorder = 3, posorder = 3)
  expected_cols <- rownames(model$glmnet.fit$beta)
  missing_cols  <- setdiff(expected_cols, colnames(feats))
  if (length(missing_cols) > 0) {
    feats[missing_cols] <- 0L
  }
  feats <- feats[, expected_cols, drop = FALSE]
  predict(model, newx = data.matrix(feats))[, 1]
}
