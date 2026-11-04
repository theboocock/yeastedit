#' Load and join SCORE chromatin / binding-context features onto cbe_df.
#'
#' SCORE (Li et al. 2024, MAGESTIC-SCORE) provides guide-level histone-mark,
#' accessibility, transcription, and position features for every NGG PAM site
#' in the s288c genome. These features encode dCas9 binding-context — they're
#' yeast-screen-specific and should be tagged as yeast_specific_features so
#' cross-species (Universal-CF) variants of the model strip them.
#'
#' Curated set (omits circular features):
#'   - SCORE.*.minmax  (full SCORE predictions — circular)
#'   - m0..m3          (DeepCRISPR editing-rate scores — overlap forecast_be)
#'   - IGR/ILR/TRL     (intergenic / tandem-repeat measures, niche)
#'
#' @param df data.frame / data.table with a `guide` column (20-mer protospacer).
#' @param score_tsv path to the pre-computed SCORE table.
#' @return df with chromatin columns added; missing guides get NA.
#'
#' @export
load_score_chromatin <- function(df,
    score_tsv = "data/svscore/s288c_NGG_PAM_sites_editing_SCORE.tsv") {
  stopifnot("guide" %in% names(df))
  feats <- score_chromatin_features()
  if (all(feats %in% names(df))) return(df)  # idempotent
  was_dt <- inherits(df, "data.table")
  s <- data.table::fread(score_tsv, select = c("guide", feats))
  out <- merge(data.table::as.data.table(df), s, by = "guide", all.x = TRUE)
  cat(sprintf("[load_score_chromatin] joined %d/%d rows (%.1f%% match)\n",
              sum(!is.na(out$H3K4me3)), nrow(out),
              100 * sum(!is.na(out$H3K4me3)) / nrow(out)))
  if (!was_dt) out <- as.data.frame(out)
  out
}

#' Canonical list of SCORE chromatin / binding-context features.
#' Used by per_class_features.R specs (added to bio_features and ysf).
#' @export
score_chromatin_features <- function() {
  c("ATACseq_ins_freq",
    "H3K4me3", "H3K9ac", "H3K18ac", "H3K27ac", "H3K36me3", "H3K79me3", "HTZ1",
    "Transcription_Cas9_bind_template_strand",
    "Transcription_Cas9_bind_non_template_strand",
    "T_score",
    "bp_to_centromere")
}
