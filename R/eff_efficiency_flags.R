# Guide-efficiency prediction: train, threshold, and flag every library guide.

guide_efficiency_flags_path <- function(path = ye_cache("guide_efficiency_flags.csv")) {
  path
}

load_guide_efficiency_flags <- function(path = guide_efficiency_flags_path(), required = FALSE) {
  if (!file.exists(path)) {
    if (required) {
      stop("Guide efficiency flags not found at '", path,
           "' — run Rscript tools/guide_efficiency/run_predictor.R first")
    }
    return(NULL)
  }
  readr::read_csv(path, show_col_types = FALSE)
}

save_guide_efficiency_flags <- function(guide_efficiency_flags, path = guide_efficiency_flags_path()) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(guide_efficiency_flags, path)
  invisible(path)
}

#' Train guide efficiency model and predict flags for all guides.
#'
#' @param training_df     Data frame of measured guides (genomic) with 'guide', 'dropout' (logical), and 'g30'.
#' @param prediction_df   Data frame of all unique guides in the library with 'guide' and 'g30'.
#' @param guide_depletion The full measured guide depletion table (for final coalesce).
#' @param guide_folding   Optional grnafold results.
#' @param seed            Random seed.
#' @return List with models, metrics, and predicted flags.
build_guide_efficiency_flags <- function(training_df,
                                         prediction_df,
                                         guide_depletion,
                                         guide_folding = NULL,
                                         seed = 42,
                                         n_folds = 5) {

  # 1. Join features to training set
  df <- training_df
  if (!is.null(guide_folding)) {
    fold_feature_cols <- setdiff(names(guide_folding), c("guide", "spacer_seq", "g30", "pam", "guide_pam_21mer"))
    df <- df %>%
      dplyr::left_join(guide_folding %>% dplyr::select(guide, dplyr::all_of(fold_feature_cols)), by = "guide")
  }

  # 2. Featurization for training
  message("Featurizing training set (", nrow(df), " guides)...")
  guide_pam_n <- paste0(df$guide, substr(as.character(df$g30), 25, 25))
  features_all <- dplyr::bind_cols(
    onehot_encode(guide_pam_n),
    onehot_dinuc(guide_pam_n),
    extract_summary_features(df$guide)
  )

  if (!is.null(guide_folding)) {
    fold_cols <- intersect(names(df), fold_feature_cols)
    features_extra <- df[, fold_cols] %>%
       dplyr::mutate(dplyr::across(dplyr::everything(), ~ dplyr::coalesce(.x, stats::median(.x, na.rm = TRUE))))
    features_all <- dplyr::bind_cols(features_all, features_extra)
  }

  # 3. Model Training — CV + Holdout recipe for benchmark-grade comparison
  #    to mammalian-trained predictors (Rule Set 3 / Rule Set 1 / CRISPRater).
  #
  # Steps:
  #   (a) Carve a sacred 10% holdout set from training_df. Never used for
  #       any training or hyperparameter selection.
  #   (b) Run K-fold CV inside the remaining 90% — used only for stability
  #       selection (per-fold LR coefficient non-zero counts).
  #   (c) Deployed model = fit_glmnet / fit_xgboost on the full 90%, with
  #       hyperparameters auto-selected by the inner cv.glmnet / xgb.cv
  #       on that 90%. Predictions on the 10% holdout are returned by
  #       the same call → those are the AUROC / F1-threshold basis.
  #   (d) All 4 baseline predictors (RS3, RS1, CRISPRater, ESM) are
  #       benchmarked on the same 10% holdout for like-for-like.
  set.seed(seed)
  holdout_size <- max(1L, round(0.1 * nrow(df)))
  holdout_idx  <- sample(nrow(df), holdout_size)
  model_idx    <- setdiff(seq_len(nrow(df)), holdout_idx)

  features_model   <- features_all[model_idx,   , drop = FALSE]
  features_holdout <- features_all[holdout_idx, , drop = FALSE]
  y_model          <- df$dropout[model_idx]
  y_holdout        <- df$dropout[holdout_idx]
  weights_model    <- ifelse(y_model == 1, sum(y_model == 0) / sum(y_model == 1), 1)

  message(sprintf("CV + Holdout split: deployed train = %d guides (90%%), holdout = %d guides (10%%)",
                  length(model_idx), length(holdout_idx)))

  # (b) K-fold CV inside the 90% for stability selection ----------------------
  set.seed(seed + 1L)
  fold_id  <- sample(rep(seq_len(n_folds), length.out = length(model_idx)))
  lr_fits  <- vector("list", n_folds)
  xgb_models_cv <- vector("list", n_folds)

  message(sprintf("Running %d-fold CV inside the 90%% (for stability selection)...", n_folds))
  for (k in seq_len(n_folds)) {
    in_fold <- which(fold_id == k)
    train_k <- setdiff(seq_along(model_idx), in_fold)
    y_train <- y_model[train_k]
    y_test  <- y_model[in_fold]
    w_k     <- ifelse(y_train == 1, sum(y_train == 0) / sum(y_train == 1), 1)
    splits_k <- split_features(features_model, train_k)
    message(sprintf("  Fold %d/%d  (train n=%d, fold-holdout n=%d)",
                    k, n_folds, length(train_k), length(in_fold)))
    lr_k  <- fit_glmnet(splits_k$train, splits_k$test, y_train, y_test, w_k,
                         sprintf("CV fold %d (stability only)", k))
    xgb_k <- fit_xgboost(splits_k$train, splits_k$test, y_train, y_test,
                          sprintf("CV fold %d (stability only)", k))
    lr_fits[[k]]       <- lr_k$fit
    xgb_models_cv[[k]] <- xgb_k$model
  }

  # (c) Deployed models = fit on FULL 90%, evaluated on 10% holdout ----------
  message("Training deployed LR + XGB on the full 90% model set; AUROC / F1 from 10% holdout...")
  X_model   <- as.matrix(features_model)
  X_holdout <- as.matrix(features_holdout)
  lr_final  <- fit_glmnet(X_model, X_holdout, y_model, y_holdout, weights_model,
                           "DEPLOYED (90% train, 10% holdout eval)")
  xgb_final <- fit_xgboost(X_model, X_holdout, y_model, y_holdout,
                            "DEPLOYED (90% train, 10% holdout eval)")

  message(sprintf("HOLDOUT — LR: AUROC %.4f / AUPRC %.4f  |  XGB: AUROC %.4f / AUPRC %.4f",
                  as.numeric(lr_final$roc$auc),  lr_final$pr$auc.integral,
                  as.numeric(xgb_final$roc$auc), xgb_final$pr$auc.integral))

  # $model / $fit  = the deployed 90%-trained model — used for deployment and for the
  #                   reported coefficients / importances
  # $fits / $models = 5 CV fold-models trained inside the 90% — stability selection only
  # $pred           = predictions on the 10% holdout
  # $roc / $pr      = AUROC / AUPRC on the 10% holdout (benchmark number)
  # $holdout_idx    = row indices into df that were held out, for downstream
  #                   like-for-like evaluation of other predictors
  lr_all  <- list(fit   = lr_final$fit,    fits   = lr_fits,    pred = lr_final$pred,
                  roc   = lr_final$roc,    pr     = lr_final$pr,
                  holdout_idx = holdout_idx)
  xgb_all <- list(model = xgb_final$model, models = xgb_models_cv, pred = xgb_final$pred,
                  roc   = xgb_final$roc,   pr     = xgb_final$pr,
                  holdout_idx = holdout_idx)

  # 4. Predict on every guide in the library
  all_guides <- prediction_df
  message("Predicting efficiency for library (", nrow(all_guides), " guides)...")
  if (!is.null(guide_folding)) {
    all_guides <- all_guides %>% dplyr::left_join(guide_folding, by = "guide")
  }

  all_guide_pam_n <- paste0(all_guides$guide, substr(as.character(all_guides$g30), 25, 25))
  all_features <- dplyr::bind_cols(
    onehot_encode(all_guide_pam_n),
    onehot_dinuc(all_guide_pam_n),
    extract_summary_features(all_guides$guide)
  )

  if (!is.null(guide_folding)) {
    features_extra_all <- all_guides[, fold_cols] %>%
       dplyr::mutate(dplyr::across(dplyr::everything(), ~ dplyr::coalesce(.x, stats::median(.x, na.rm = TRUE))))
    all_features <- dplyr::bind_cols(all_features, features_extra_all)
  }

  # Deployment predictions from the XGB model fitted on the full 90% train split.
  all_guides$lr_nonfunctional_prob  <- predict(xgb_all$model, as.matrix(all_features))
  all_guides$guide_efficiency_score <- 1 - all_guides$lr_nonfunctional_prob

  # Thresholding from the XGB held-out ROC.
  all_coords <- pROC::coords(xgb_all$roc, "all", ret = c("threshold", "sensitivity", "specificity", "precision"))
  all_coords <- all_coords[all_coords$precision > 0, ]
  all_coords$f1 <- with(all_coords, 2 * precision * sensitivity / (precision + sensitivity))
  f1_threshold <- all_coords$threshold[which.max(all_coords$f1)]

  # guide_predicted_efficient: the model's boolean classification
  all_guides$guide_predicted_efficient <- all_guides$lr_nonfunctional_prob < f1_threshold

  # 5. Coalesce with empirical observation
  message("Coalescing model predictions with empirical screen data...")
  all_guides <- all_guides %>%
    dplyr::left_join(guide_depletion %>% dplyr::select(guide, good_guide), by = "guide") %>%
    dplyr::mutate(guide_is_efficient = dplyr::coalesce(good_guide, guide_predicted_efficient))

  list(
    training_df = df,
    lr_all = lr_all,
    xgb_all = xgb_all,
    f1_threshold = f1_threshold,
    threshold_scan = all_coords,
    all_guides = all_guides,
    features_all = features_all,
    # lr_coef_df = coefficients from the LR fitted on the full 90% split. Adds
    # `n_nonzero_folds` (0..n_folds) — Meinshausen & Bühlmann-style
    # stability count: in how many of the 5 CV-fold LR fits was this
    # feature selected (non-zero at lambda.min)? n_nonzero_folds = n_folds
    # means the feature is robustly selected across all CV folds.
    lr_coef_df = {
      cf_final <- stats::coef(lr_all$fit, s = lr_all$fit$lambda.min)
      final_df <- data.frame(feature = rownames(cf_final),
                              coefficient = as.numeric(cf_final))
      # selection frequency across the 5 CV-fold LR fits
      nz_counts <- Reduce(`+`, lapply(lr_all$fits, function(fit) {
        cf <- stats::coef(fit, s = fit$lambda.min)
        m  <- match(final_df$feature, rownames(cf))
        as.integer(!is.na(m) & !is.na(as.numeric(cf)[m]) & as.numeric(cf)[m] != 0)
      }))
      final_df$n_nonzero_folds <- nz_counts
      final_df %>% dplyr::filter(coefficient != 0, feature != "(Intercept)")
    }
  )
}
