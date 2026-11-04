#' Flag the representative guide per focal edit (best-guide-per-variant).
#'
#' Marks a single representative guide for each focal edit (\code{gEdit}) by an
#' EFFECT-INDEPENDENT lexicographic rule:
#' \enumerate{
#'   \item fewest \code{bases.edited} (least bystander -> effect attributable
#'         to the focal variant),
#'   \item then highest \code{forecast_be_score} (most active -> edit most
#'         likely made -> least null-attenuation),
#'   \item then smallest \code{std.error} (most precise).
#' }
#' None of the three criteria looks at the measured \code{estimate}, so the
#' representative's estimate/FDR carries no winner's-curse bias.
#'
#' This is a SELECTION flag, not a FILTER: every variant keeps exactly one
#' representative and no variant is ever dropped. Variant-level reporting
#' filters on \code{is_variant_rep}; gene-level and bystander analyses ignore
#' it and use all guides. Rows with no \code{gEdit} (non-targeting / randomer
#' controls) are all flagged \code{TRUE} (nothing to collapse).
#'
#' @param dt A data.table with \code{gEdit}, \code{bases.edited},
#'   \code{forecast_be_score} and \code{std.error}.
#' @return \code{dt} (a copy, original row order preserved) with a logical
#'   \code{is_variant_rep} column added.
#' @export
mark_variant_representative <- function(dt) {
  stopifnot(data.table::is.data.table(dt))
  req <- c("gEdit", "bases.edited", "forecast_be_score", "std.error")
  miss <- setdiff(req, names(dt))
  if (length(miss))
    stop("mark_variant_representative: missing column(s): ", paste(miss, collapse = ", "))
  dt <- data.table::copy(dt)
  dt[, `:=`(
    .be  = data.table::fifelse(is.na(bases.edited),      Inf,  as.numeric(bases.edited)),
    .act = data.table::fifelse(is.na(forecast_be_score), -Inf, forecast_be_score),
    .ord = .I
  )]
  data.table::setorder(dt, gEdit, .be, -.act, std.error)
  dt[, is_variant_rep := is.na(gEdit) | !duplicated(gEdit)]
  data.table::setorder(dt, .ord)          # restore original row order
  dt[, c(".be", ".act", ".ord") := NULL]
  dt[]
}
