#!/usr/bin/env Rscript
## Published CRISPR on-target scores for the full guide design.
##
## THIS IS THE GENUINE tools/ CASE. The directory policy puts in tools/ anything
## that produces a feature column from a non-local model, and this runs three
## published scoring models out of crisprScore -- RuleSet3 through Python, via
## basilisk. Contrast edit_bystander_consequences.R, which looked like a tools/
## job but only enumerates positions and calls predictCoding(), so it lives in
## R/ with a cache like any other derived table.
##
## Ported from 2025_jan/tools/crispr_tool_scores/01_build_scores.R. Same three
## models, same inputs, same output columns. What changed:
##   - loads yeastedit from source instead of devtools::load_all(".")
##   - resolves its own paths rather than assuming cwd is the data repo
##   - --n for a smoke test, because RuleSet3 over 482,792 guides is not quick
##   - refuses to write an empty or all-NA table (see project-empty-cache-poisoning)
##
## IT DOES NOT READ THE SCREEN. load_guide_annotation_universe() reads only the
## array and the twist order, so this is a design-arm artifact and re-runs when
## the GUIDE UNIVERSE changes, not when you refit. The shipped CSV carries six
## fitness columns (statistic, estimate, good_guide, non_functional, z_score,
## is_rguide) that are residue from an older version of this script, before the
## transmute() below narrowed it. Nothing reads them: the only consumer,
## join_cbe_features(), selects guide + score_rs1 + score_rs3 + score_rater.

args <- commandArgs(trailingOnly = TRUE)
argv <- function(flag, default = NULL) {
  if (!(flag %in% args)) return(default)
  args[match(flag, args) + 1L]
}
N <- as.integer(argv("--n", NA_character_))

## Tree root: .../yeastedit/tools/crispr_tool_scores -> three up.
P <- local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(f)) dirname(sub("^--file=", "", f[1])) else getwd()
  normalizePath(file.path(d, "..", "..", ".."), mustWork = TRUE)
})
## The package still carries relative defaults ("data/arrays/BE_array_101624.qs"),
## and the symlink tree that satisfies them lives in base_editor_manifest/build/
## (pipeline/ until it moved there on 2026-11-11). Same reason build/_common.R pins the cwd.
setwd(file.path(P, "base_editor_manifest", "build"))
options(yeastedit.cache_dir = file.path(P, "yeastedit", "data", "cache"))

suppressWarnings(suppressMessages({
  devtools::load_all(file.path(P, "yeastedit"), quiet = TRUE)
  library(crisprScore)
}))
say <- function(...) message(sprintf(...))
OUT <- argv("--out", ye_cache("crispr_tool_scores.csv"))

say("guide universe (array + twist order, no screen)")
df <- load_guide_annotation_universe() |>
  dplyr::distinct(guide, .keep_all = TRUE) |>
  dplyr::filter(!is.na(guide), !is.na(g30)) |>
  dplyr::transmute(
    guide,
    g30                = toupper(as.character(g30)),
    gRNA               = toupper(as.character(guide)),
    is_targeting_guide = dplyr::coalesce(is_targeting_guide, FALSE),
    consequence        = CONSEQUENCE
  )
say("  %s guides with a 30-mer context", format(nrow(df), big.mark = ","))
if (!is.na(N) && N < nrow(df)) {
  df <- df[seq_len(N), , drop = FALSE]
  say("  capped at %s for a smoke test", format(nrow(df), big.mark = ","))
}

## RuleSet1 and RuleSet3 score the 30-mer context; CRISPRater scores the 20-mer
## protospacer. Keeping the original's tryCatch: a model that fails leaves its
## column absent rather than killing the other two, which matters because
## RuleSet3 is the one that needs a working Python environment.
score <- function(label, f) {
  say("  %s ...", label)
  t0 <- Sys.time()
  r <- tryCatch(f(), error = function(e) { say("    FAILED: %s", conditionMessage(e)); NULL })
  if (!is.null(r)) say("    done in %.1f min", as.numeric(Sys.time() - t0, units = "mins"))
  r
}
say("scoring %s guides", format(nrow(df), big.mark = ","))
rs1   <- score("RuleSet1",   function() crisprScore::getRuleSet1Scores(df$g30))
rater <- score("CRISPRater", function() crisprScore::getCRISPRaterScores(df$gRNA))
## RuleSet3 in chunks. crisprScore hands every sequence to one Python process, which
## over the full 482,823 died without writing its output ("cannot open the connection",
## 2026-11-17; a 300-guide run was fine). Each guide is scored on its own, so chunking
## changes nothing but memory.
RS3_CHUNK <- 50000L
rs3   <- score("RuleSet3",   function() {
  idx <- split(seq_len(nrow(df)), ceiling(seq_len(nrow(df)) / RS3_CHUNK))
  do.call(rbind, lapply(seq_along(idx), function(i) {
    say("    chunk %d/%d", i, length(idx))
    crisprScore::getRuleSet3Scores(df$g30[idx[[i]]], tracrRNA = "Hsu2013")
  }))
})

if (!is.null(rs1))   df$score_rs1   <- rs1$score
if (!is.null(rs3))   df$score_rs3   <- rs3$score
if (!is.null(rater)) df$score_rater <- rater$score

## An all-NA or empty table caches and then joins as all-NA, which is how the
## mutfunc screens were lost on 2026-10-21. Fail instead of writing it.
## All three or nothing. The tryCatch above once let a failed RuleSet3 through, and the
## table was written with two of its three scores (2026-11-17); joined, that is an
## all-NA score_rs3 column with no error anywhere.
got <- intersect(c("score_rs1", "score_rs3", "score_rater"), names(df))
if (nrow(df) == 0L || length(got) < 3L)
  stop("refusing to write: model(s) failed: ",
       paste(setdiff(c("score_rs1", "score_rs3", "score_rater"), got), collapse = ", "),
       call. = FALSE)
for (cc in got)
  say("  %-12s %s non-NA of %s", cc, format(sum(!is.na(df[[cc]])), big.mark = ","),
      format(nrow(df), big.mark = ","))
if (all(vapply(got, function(cc) all(is.na(df[[cc]])), TRUE)))
  stop("refusing to write: every score column is all-NA", call. = FALSE)

save_crispr_tool_scores(df, path = OUT)
say("\nwrote %s: %s guides x %d columns (%s)", OUT, format(nrow(df), big.mark = ","),
    ncol(df), paste(got, collapse = ", "))
