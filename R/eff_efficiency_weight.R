#' Per-guide efficiency weight from editor predictors.
#'
#' Returns a [0, 1]-scaled weight per row of `df` for use as `weights = ...`
#' in `glm()` / `lm()`. Default is the geometric mean of `OSpred` and
#' `forecast_be_score` (both validated as efficiency proxies on
#' PTC-in-essential anchors). When one predictor is NA, falls back to the
#' other so guides with a single available score are not dropped.
#'
#' @param df Data frame with one or more of the columns named in `cols`.
#' @param cols Character vector of efficiency-predictor columns to combine.
#'   Default: `c("OSpred", "forecast_be_score")`.
#' @param method Aggregation method. `"geometric"` (default) takes the
#'   geometric mean of available predictors per row; `"min"` takes the
#'   element-wise minimum (more conservative — both predictors must agree the
#'   guide is efficient).
#' @return Numeric vector of length `nrow(df)`. Rows with no available
#'   predictor get `NA_real_` so `glm()` drops them.
#' @export
guide_efficiency_weight <- function(df,
                                    cols = c("OSpred", "forecast_be_score"),
                                    method = c("geometric", "min")) {
  method <- match.arg(method)
  cols <- intersect(cols, names(df))
  if (length(cols) == 0L) {
    stop("None of the requested efficiency-predictor columns are present: ",
         paste(cols, collapse = ", "), call. = FALSE)
  }

  m <- as.matrix(df[, cols, drop = FALSE])
  m[m < 0 | !is.finite(m)] <- NA_real_
  m <- pmin(m, 1, na.rm = FALSE)  # cap at 1 in case a predictor exceeds it

  out <- switch(method,
    geometric = {
      log_m <- log(pmax(m, .Machine$double.eps))
      n_avail <- rowSums(!is.na(log_m))
      log_mean <- rowSums(log_m, na.rm = TRUE) / pmax(n_avail, 1L)
      out <- exp(log_mean)
      out[n_avail == 0L] <- NA_real_
      out
    },
    min = apply(m, 1L, function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE))
  )

  unname(out)
}
