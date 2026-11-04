# Guide prediction ML model utilities

# ── OSpred featurization (CRISPRpred, Rahman & Rahman, PLOS ONE 2017) ─────────

#' Build sequence/position feature matrix for OSpred lasso model
#'
#' @param sequences Character vector of guide sequences.
#' @param string    Alphabet vector, e.g. c("A","T","C","G").
#' @param seq       Include k-mer count features.
#' @param seqorder  Maximum k for k-mer counts (default 2).
#' @param pos       Include positional k-mer features.
#' @param posorder  Maximum k for positional features (default 2).
#' @return data.frame of features (one row per sequence).
featurization <- function(sequences, string, seq = TRUE, seqorder = 2,
                          pos = TRUE, posorder = 2) {
  total    <- 0
  features <- data.frame(Serial = seq_along(sequences))

  if (seq) {
    for (s in 1:seqorder) {
      permu <- gtools::permutations(n = length(string), r = s, v = string,
                                    repeats.allowed = TRUE)
      for (i in seq_len(nrow(permu))) {
        pat  <- paste(permu[i, ], collapse = "")
        temp <- countpattern(sequences, pat)
        if (sum(temp) > 0) {
          features[[pat]] <- temp
        }
        total <- total + 1
      }
      cat(s, " order seq. features:", nrow(permu),
          ":total features = ", total, "\n")
    }
  }

  if (pos) {
    minlength <- min(nchar(as.character(sequences)))
    for (p in 1:posorder) {
      permu <- gtools::permutations(n = length(string), r = p, v = string,
                                    repeats.allowed = TRUE)
      ps <- 0
      for (i in seq_len(nrow(permu))) {
        for (j in seq_len(minlength - ncol(permu) + 1)) {
          pat  <- paste(permu[i, ], collapse = "")
          temp <- findposition(sequences, pat, j)
          if (sum(temp) > 0) {
            features[[paste0(pat, "_", j)]] <- temp
          }
          ps    <- ps    + 1
          total <- total + 1
        }
      }
      cat(p, "order pos. features:", ps, ":total features = ", total, "\n")
    }
  }

  features$Serial <- NULL
  features
}

findposition <- function(sequence, pattern, position) {
  # From CRISPRpred, Rahman & Rahman, PLOS ONE 2017
  unlist(lapply(sequence, function(s) {
    hits <- gregexpr(pattern = pattern, text = toString(s))[[1]]
    if (position %in% hits) 1L else 0L
  }))
}

countpattern <- function(sequence, pattern) {
  # From CRISPRpred, Rahman & Rahman, PLOS ONE 2017
  unlist(lapply(sequence, function(s) {
    hits <- gregexpr(pattern = pattern, text = toString(s))[[1]]
    if (hits[1] == -1L) 0L else length(hits)
  }))
}

# ── PAM / feature helpers ─────────────────────────────────────────────────────

get_pam_from_g30 <- function(g30) {
  pam <- substr(g30, 25, 27)
  return(pam)
}

onehot_encode <- function(seqs) {
  seqs <- toupper(seqs)
  nts  <- c("A", "C", "G", "T")
  n_pos <- nchar(seqs[1])

  mat <- do.call(cbind, lapply(1:n_pos, function(pos) {
    nt_at_pos <- substr(seqs, pos, pos)
    do.call(cbind, lapply(nts, function(nt) {
      as.integer(nt_at_pos == nt)
    }))
  }))

  colnames(mat) <- paste0("pos", rep(1:n_pos, each = 4), "_", rep(nts, n_pos))
  as.data.frame(mat)
}

onehot_dinuc <- function(seqs) {
  seqs   <- toupper(seqs)
  dinucs <- c("AA","AC","AG","AT","CA","CC","CG","CT",
              "GA","GC","GG","GT","TA","TC","TG","TT")
  n_pos <- nchar(seqs[1]) - 1

  mat <- do.call(cbind, lapply(1:n_pos, function(pos) {
    dn_at_pos <- substr(seqs, pos, pos + 1)
    do.call(cbind, lapply(dinucs, function(dn) {
      as.integer(dn_at_pos == dn)
    }))
  }))

  colnames(mat) <- paste0("pos", rep(1:n_pos, each = 16), "_", rep(dinucs, n_pos))
  as.data.frame(mat)
}

extract_summary_features <- function(seqs) {
  seqs <- toupper(seqs)

  # Global composition
  gc     <- stringr::str_count(seqs, "[GC]") / nchar(seqs)
  a_frac <- stringr::str_count(seqs, "A")    / nchar(seqs)
  t_frac <- stringr::str_count(seqs, "T")    / nchar(seqs)
  g_frac <- stringr::str_count(seqs, "G")    / nchar(seqs)
  c_frac <- stringr::str_count(seqs, "C")    / nchar(seqs)

  # Position-specific GC (4 windows of 5nt)
  pos_gc <- sapply(1:4, function(i) {
    start <- (i - 1) * 5 + 1
    end   <- i * 5
    stringr::str_count(substr(seqs, start, end), "[GC]") / 5
  })
  pos_gc <- as.data.frame(pos_gc)
  colnames(pos_gc) <- paste0("gc_pos", 1:4)

  # Homopolymer runs
  longest_homopolymer <- sapply(seqs, function(s) {
    runs <- regmatches(s, gregexpr("(.)\\1+", s))[[1]]
    if (length(runs) == 0) return(1)
    max(nchar(runs)) + 1
  })
  has_homopolymer4 <- as.integer(longest_homopolymer >= 4)

  # Dinucleotide frequencies
  dinucs <- c("AA","AC","AG","AT","CA","CC","CG","CT",
              "GA","GC","GG","GT","TA","TC","TG","TT")
  dinuc_mat <- sapply(dinucs, function(dn) {
    stringr::str_count(seqs, dn) / (nchar(seqs) - 1)
  })
  colnames(dinuc_mat) <- paste0("dinuc_", dinucs)

  # Melting temperature (Wallace rule)
  tm <- 2 * stringr::str_count(seqs, "[AT]") + 4 * stringr::str_count(seqs, "[GC]")

  # Terminal nucleotides
  first_nt_G <- as.integer(substr(seqs, 1, 1) == "G")
  last_nt_G  <- as.integer(substr(seqs, nchar(seqs), nchar(seqs)) == "G")
  last_nt_C  <- as.integer(substr(seqs, nchar(seqs), nchar(seqs)) == "C")

  dplyr::bind_cols(
    tibble::tibble(
      gc, a_frac, t_frac, g_frac, c_frac,
      longest_homopolymer, has_homopolymer4,
      tm, first_nt_G, last_nt_G, last_nt_C
    ),
    pos_gc,
    tibble::as_tibble(dinuc_mat)
  )
}


extract_all_features <- function(seqs) {
  dplyr::bind_cols(
    onehot_encode(seqs),        # 80 features
    onehot_dinuc(seqs),         # 304 features
    extract_summary_features(seqs)  # 31 features
  )
}

split_features <- function(feat_df, train_idx) {
  list(
    train = as.matrix(feat_df[train_idx, ]),
    test  = as.matrix(feat_df[-train_idx, ])
  )
}

fit_glmnet <- function(X_train, X_test, y_train, y_test, weights, label, seed = 42L) {
  cat("\n--- glmnet:", label, "---\n")
  set.seed(seed)

  cv_fit <- glmnet::cv.glmnet(X_train, y_train,
                      family       = "binomial",
                      alpha        = 0.5,
                      nfolds       = 5,
                      type.measure = "mse",
                      weights      = weights)
  pred <- predict(cv_fit, X_test, s = cv_fit$lambda.min, type = "response")[, 1]
  roc_ <- pROC::roc(y_test, pred, quiet = TRUE)
  pr_  <- PRROC::pr.curve(scores.class0 = pred[y_test == 1],
                   scores.class1 = pred[y_test == 0],
                   curve = TRUE)

  cat("ROC-AUC:", round(pROC::auc(roc_), 4), " PR-AUC:", round(pr_$auc.integral, 4), "\n")

  list(fit = cv_fit, pred = pred, roc = roc_, pr = pr_)
}

fit_xgboost <- function(X_train, X_test, y_train, y_test, label, seed = 42L) {
  cat("\n--- XGBoost:", label, "---\n")
  set.seed(seed)

  dtrain <- xgboost::xgb.DMatrix(X_train, label = y_train)
  dtest  <- xgboost::xgb.DMatrix(X_test,  label = y_test)

  params <- list(
    objective        = "binary:logistic",
    eval_metric      = "aucpr",
    eta              = 0.1,
    max_depth        = 6,
    subsample        = 0.8,
    colsample_bytree = 0.8,
    scale_pos_weight = sum(y_train == 0) / sum(y_train == 1),
    nthread          = parallel::detectCores() - 1,
    seed             = seed
  )

  xgb_cv <- xgboost::xgb.cv(params = params, data = dtrain, nrounds = 300,
                   nfold = 3, verbose = 0, early_stopping_rounds = 20)

  # xgboost 3.x moved best_iteration to xgb_cv$early_stop$best_iteration.
  # Check both locations; fall back to evaluation_log argmax if neither set.
  best_nrounds <- {
    v <- xgb_cv$early_stop$best_iteration %||% xgb_cv$best_iteration
    if (!is.null(v) && length(v) > 0) v
    else which.max(xgb_cv$evaluation_log$test_aucpr_mean)
  }

  model <- xgboost::xgb.train(params = params, data = dtrain,
                     nrounds = best_nrounds, verbose = 0)

  pred <- predict(model, dtest)
  roc_ <- pROC::roc(y_test, pred, quiet = TRUE)
  pr_  <- PRROC::pr.curve(scores.class0 = pred[y_test == 1],
                   scores.class1 = pred[y_test == 0],
                   curve = TRUE)

  cat("ROC-AUC:", round(pROC::auc(roc_), 4), " PR-AUC:", round(pr_$auc.integral, 4), "\n")

  list(model = model, pred = pred, roc = roc_, pr = pr_)
}

fit_glmnet_regression <- function(X_train, X_test, y_train, y_test, label, seed = 42L) {
  cat("\n--- glmnet regression:", label, "---\n")
  set.seed(seed)

  cv_fit <- glmnet::cv.glmnet(X_train, y_train,
                      family        = "gaussian",
                      alpha         = 0.5,
                      nfolds        = 5,
                      type.measure  = "mse",
                      parallel      = TRUE)

  pred <- predict(cv_fit, X_test, s = cv_fit$lambda.min)[, 1]
  r2   <- cor(pred, y_test)^2
  cor_ <- cor(pred, y_test, method = "spearman")
  cat("R²:", round(r2, 4), " Spearman r:", round(cor_, 4), "\n")

  list(fit = cv_fit, pred = pred, r2 = r2, spearman = cor_)
}

fit_xgboost_regression <- function(X_train, X_test, y_train, y_test, label, seed = 42L) {
  cat("\n--- XGBoost regression:", label, "---\n")
  set.seed(seed)

  dtrain <- xgboost::xgb.DMatrix(X_train, label = y_train)
  dtest  <- xgboost::xgb.DMatrix(X_test,  label = y_test)

  params <- list(
    objective        = "reg:squarederror",
    eval_metric      = "rmse",
    eta              = 0.05,
    max_depth        = 6,
    subsample        = 0.8,
    colsample_bytree = 0.8,
    nthread          = parallel::detectCores() - 1,
    seed             = seed
  )

  xgb_cv <- xgboost::xgb.cv(params = params, data = dtrain, nrounds = 500,
                   nfold = 5, verbose = 0, early_stopping_rounds = 50)

  # xgboost 3.x moved best_iteration to xgb_cv$early_stop$best_iteration.
  best_nrounds <- xgb_cv$early_stop$best_iteration %||% xgb_cv$best_iteration
  if (is.null(best_nrounds) || length(best_nrounds) == 0)
    best_nrounds <- which.min(xgb_cv$evaluation_log$test_rmse_mean)

  model <- xgboost::xgb.train(params = params, data = dtrain,
                     nrounds = best_nrounds, verbose = 0)

  pred <- predict(model, dtest)
  r2   <- cor(pred, y_test)^2
  cor_ <- cor(pred, y_test, method = "spearman")
  cat("R²:", round(r2, 4), " Spearman r:", round(cor_, 4), "\n")

  list(model = model, pred = pred, r2 = r2, spearman = cor_)
}

calibration_plot <- function(pred, actual, model_name, n_bins = 10) {
  bins <- cut(pred, breaks = seq(0, 1, length.out = n_bins + 1), include.lowest = TRUE)
  cal  <- tapply(actual, bins, mean)
  mid  <- seq(1/(2*n_bins), 1 - 1/(2*n_bins), length.out = n_bins)
  plot(mid, cal, xlim = c(0, 1), ylim = c(0, 1),
       xlab = "Mean predicted probability", ylab = "Observed non-functional rate",
       main = paste("Calibration --", model_name), pch = 19, col = "steelblue")
  abline(0, 1, lty = 2, col = "grey50")
}
