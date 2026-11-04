## yeastedit/R/fit_gene_level_controls.R -- per-gene effect with the editing nuisances
## carried as covariates.
##
## A weighted gene fixed-effect fit (fixest) on variant-level estimates, with activity,
## in-window edit count and the tiered off-window burden entering as controls, optionally
## interacted with a variant-class column. Every column name is a parameter, so the same
## fit serves coding genes, noncoding loci and any other grouping.
##
## It calls attach_tiered_burden_z() for the burden block; off-target flags are NOT added
## here, because this fit is used on groupings where the off-target cache may not cover
## every guide. A caller that wants them attaches them first and passes covariates.

#' Per-gene fixed effect on raw estimate with activity / bystander controls.
#'
#' Frisch-Waugh-Lovell formulation of the gene-level effect: fit
#' \code{estimate ~ gene + activity + bystander + bases.edited} (gaussian)
#' on the supplied variant-level data, then extract the per-gene
#' coefficient. The gene effect is identified from cross-gene variation
#' at matched activity / bystander values, no per-variant residualization.
#'
#' Used for cross-screen comparisons (Sadhu, Costanzo) where a single
#' per-gene effect size is correlated with an external per-gene
#' score. The activity / bystander confound is handled at the gene-
#' level inference step rather than via per-variant Mundlak
#' residualization.
#'
#' @param d data.frame with estimate, gene_col, and the covariate columns.
#' @param gene_col character; gene identifier column (default "GENEID").
#' @param activity_col character; activity covariate (default
#'   "forecast_be_score").
#' @param bases_edited_col character; bases edited covariate.
#' @param bystander_cols character; auto-detect from `^bystander_.*_count_`.
#' @param class_col character or NULL; if provided AND multiple classes
#'   are present, includes \code{CONSEQUENCE * (activity + bystander)}
#'   interactions in the model so class-specific slopes are absorbed.
#' @param min_n_per_gene integer; minimum variants per gene to keep
#'   (default 2 — single-variant genes contribute the gene intercept
#'   directly but are non-informative for the activity slope).
#' @param weighted logical; if TRUE, weight by 1/std.error² (inverse-
#'   variance weighting, default TRUE).
#' @return data.frame with one row per gene: gene_col, n, effect, se,
#'   z, p.
#' @export
fit_gene_level_with_controls <- function(d,
                                          gene_col = "GENEID",
                                          response_col = "estimate",
                                          se_col = "std.error",
                                          activity_col = "forecast_be_score",
                                          bases_edited_col = "bases.edited",
                                          bystander_cols = NULL,
                                          class_col = NULL,
                                          covariates = TRUE,
                                          min_n_per_gene = 2L,
                                          weighted = TRUE) {
  d <- as.data.frame(d)
  stopifnot(response_col %in% names(d), se_col %in% names(d),
            gene_col %in% names(d))
  if (!requireNamespace("fixest", quietly = TRUE))
    stop("fixest is required for fit_gene_level_with_controls()")

  ## Covariate terms (activity + edit count + tiered burden). Skipped when
  ## covariates = FALSE, e.g. the response is ALREADY covariate-adjusted
  ## (an already-adjusted response); re-adding them would double-adjust, so the
  ## gene effect is then just the gene fixed effect on the adjusted response.
  cov_terms <- character(0)
  if (covariates) {
    stopifnot(activity_col %in% names(d))
    d$activity_z <- as.numeric(scale(d[[activity_col]]))
    cov_terms <- "activity_z"
    if (!is.null(bases_edited_col) && bases_edited_col %in% names(d)) {
      d$bases_edited_z <- as.numeric(scale(d[[bases_edited_col]]))
      cov_terms <- c(cov_terms, "bases_edited_z")
    }
    bz <- attach_tiered_burden_z(d)
    d <- bz$d
    cov_terms <- c(cov_terms, bz$z_cols)
  }

  multi_class <- !is.null(class_col) && class_col %in% names(d) &&
                   length(unique(d[[class_col]])) > 1
  ## RHS: class × covariates when both present; class main effect or covariates
  ## alone otherwise; intercept-only when neither (pure gene FE).
  if (multi_class && length(cov_terms)) {
    cov_rhs <- sprintf("%s * (%s)", class_col, paste(cov_terms, collapse = " + "))
  } else if (multi_class) {
    cov_rhs <- class_col
  } else if (length(cov_terms)) {
    cov_rhs <- paste(cov_terms, collapse = " + ")
  } else {
    cov_rhs <- "1"
  }

  cnt <- table(d[[gene_col]])
  keep <- names(cnt)[cnt >= min_n_per_gene]
  d <- d[d[[gene_col]] %in% keep, , drop = FALSE]
  d[[gene_col]] <- factor(d[[gene_col]], levels = keep)

  keep_cols <- c(response_col, se_col, gene_col, cov_terms,
                 if (multi_class) class_col)
  ok <- stats::complete.cases(d[, keep_cols, drop = FALSE])
  d_fit <- d[ok, , drop = FALSE]
  w <- if (weighted) 1 / d_fit[[se_col]]^2 else rep(1, nrow(d_fit))

  ## fixest demeans on gene FE for fast estimation of covariate slopes
  ## (orders of magnitude faster than dense lm at this scale). The gene
  ## fixed effects themselves are recovered via fixef().
  fmla <- stats::as.formula(sprintf("%s ~ %s | %s", response_col, cov_rhs, gene_col))
  fit <- if (weighted) {
    fixest::feols(fmla, data = d_fit, weights = w)
  } else {
    fixest::feols(fmla, data = d_fit)
  }
  fe <- fixest::fixef(fit, sorted = FALSE)
  gene_effects <- fe[[gene_col]]
  gene_ids <- names(gene_effects)

  ## Per-gene SE for the joint fixed-effect coefficient. Model-based:
  ##   SE_g = sigma_hat * sqrt(1 / sum(w_g))
  ## where sigma_hat² is the residual variance from the joint fit and
  ## w_g are the per-variant weights for gene g. This is the proper
  ## regression SE assuming the residual variance applies uniformly; it
  ## is wider than the pure inverse-variance SE (which assumes per-variant
  ## std.error IS the residual SD), so weakly-affected genes are not
  ## inflated to significance by tight per-variant std.errors.
  resid_v <- stats::residuals(fit)
  df_res <- fit$nobs - length(gene_ids) - length(fit$coefficients)
  df_res <- max(df_res, 1)
  sigma2 <- sum(w * resid_v^2) / df_res

  by_gene <- split(seq_along(d_fit[[gene_col]]), d_fit[[gene_col]])
  iv_se <- vapply(gene_ids, function(g) {
    sqrt(sigma2 / sum(w[by_gene[[g]]]))
  }, numeric(1))

  t_v <- gene_effects / iv_se
  p_v <- 2 * stats::pt(-abs(t_v), df = df_res)

  data.frame(
    setNames(list(gene_ids), gene_col),
    n      = as.integer(table(d_fit[[gene_col]])[gene_ids]),
    effect = unname(gene_effects),
    se     = unname(iv_se),
    t      = unname(t_v),
    p      = unname(p_v),
    row.names = NULL,
    stringsAsFactors = FALSE)
}
