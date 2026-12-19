#' Simulate bystander C->T edits at every editable position in a guide and
#' tally the resulting consequences per guide × tier × class.
#'
#' For each guide we enumerate protospacer-relative positions outside the
#' canonical CBE window 4-8 (default −4..3 + 9..26). At each position we
#' check the + strand base; if it is "C" we emit a simulated SNV (REF=C,
#' ALT=T on + strand), then run predictCoding once over the whole batch.
#'
#' Coordinate mapping (gUID structure: chr_gpos_protospacer_strand):
#'   + strand: gpos = first PAM base. + coord at protospacer-rel position p
#'             is gpos − 21 + p.
#'   − strand: gpos = first PAM base on minus reading. + coord at position p
#'             is gpos + 23 − p.
#' + strand base at each candidate genomic coord is queried from BSgenome.
#'
#' Tiers (from per-position empirical bystander correlations on syn rows):
#'   high  : positions {10, 16}
#'   other : positions {3, 9, 11, 12}
#'   outer : everything else outside 4-8
#'
#' @param df          data frame with column gUID
#' @param txdb        TxDb for predictCoding
#' @param genome      BSgenome object (defaults to sacCer3)
#' @param positions   protospacer-relative positions to scan (default skips 4-8)
#' @return data frame keyed by gUID with one row per gUID and one count column
#'         per (consequence × tier).
simulate_bystander_consequences <- function(
  df,
  txdb,
  genome    = BSgenome.Scerevisiae.UCSC.sacCer3::BSgenome.Scerevisiae.UCSC.sacCer3,
  positions = 1:20,
  return_sims = FALSE
) {
  ## return_sims=TRUE additionally attaches the per-bystander table (with the
  ## predicted AA change) as attr(result, "sims"); default FALSE leaves the
  ## canonical per-gUID count output unchanged (used by the ESM1b-weighted
  ## bystander-burden builder, which lives in the analysis tree, not here).
  stopifnot("gUID" %in% names(df))
  parts     <- data.table::tstrsplit(df$gUID, "_", fixed = TRUE)
  chr       <- parts[[1]]
  gpos      <- as.integer(parts[[2]])
  guide_seq <- parts[[3]]
  gstrand   <- parts[[4]]
  plus_idx  <- gstrand == "+"
  minus_idx <- gstrand == "-"

  tier_of <- function(p) {
    ifelse(p %in% 4:8,             "canonical",
    ifelse(p %in% c(10, 16),       "high",
    ifelse(p %in% c(3, 9, 11, 12), "other", "outer")))
  }

  # Genomic + strand REF/ALT depend on which strand the deaminase edits:
  #   + guide → edits + strand C (REF=C, ALT=T on + strand)
  #   − guide → edits − strand C = + strand G (REF=G, ALT=A on + strand)
  ref_per_row <- ifelse(plus_idx, "C", "G")
  alt_per_row <- ifelse(plus_idx, "T", "A")

  rows <- vector("list", length(positions))
  for (i in seq_along(positions)) {
    p <- positions[i]
    coord <- integer(nrow(df))
    coord[plus_idx]  <- gpos[plus_idx]  - 21L + p
    coord[minus_idx] <- gpos[minus_idx] + 23L - p
    # Editability: the C exists on the *guide* strand at position p.
    # Only positions 1..20 sit on the guide; for flank positions (-4..0,
    # 21..26) we need to query BSgenome and respect strand.
    if (p >= 1 && p <= 20) {
      base_on_guide_strand <- substr(guide_seq, p, p)
    } else {
      gr_p <- GenomicRanges::GRanges(
        seqnames = chr,
        ranges   = IRanges::IRanges(start = coord, width = 1L),
        strand   = "+"
      )
      plus_base <- as.character(BSgenome::getSeq(genome, gr_p))
      base_on_guide_strand <- plus_base
      # For − guides, guide-strand base = complement(+ strand base)
      base_on_guide_strand[minus_idx] <- chartr("ACGT", "TGCA",
                                                plus_base[minus_idx])
    }
    keep <- base_on_guide_strand == "C"
    if (!any(keep)) next
    rows[[i]] <- data.frame(
      gUID     = df$gUID[keep],
      chr      = chr[keep],
      pos      = coord[keep],
      ref      = ref_per_row[keep],
      alt      = alt_per_row[keep],
      position = p,
      tier     = tier_of(p),
      stringsAsFactors = FALSE
    )
  }
  sims <- do.call(rbind, rows)
  if (is.null(sims) || nrow(sims) == 0) {
    return(data.frame(gUID = df$gUID, stringsAsFactors = FALSE))
  }
  message(sprintf("[bystander] simulating %d bystander C->T edits across %d guides...",
                  nrow(sims), dplyr::n_distinct(sims$gUID)))

  gr <- GenomicRanges::GRanges(
    seqnames = sims$chr,
    ranges   = IRanges::IRanges(start = sims$pos, width = 1L),
    strand   = "+"
  )
  gr$REF <- Biostrings::DNAStringSet(sims$ref)
  gr$ALT <- Biostrings::DNAStringSet(sims$alt)
  S4Vectors::mcols(gr)$sim_id <- seq_len(nrow(sims))
  GenomeInfoDb::seqlevels(gr) <- union(
    GenomeInfoDb::seqlevels(gr), GenomeInfoDb::seqlevels(txdb))

  message("[bystander] running predictCoding...")
  pCs <- suppressWarnings(
    VariantAnnotation::predictCoding(gr, txdb, seqSource = genome,
                                     varAllele = gr$ALT,
                                     ignore.strand = TRUE)
  )

  pc_df <- data.frame(
    sim_id      = S4Vectors::mcols(pCs)$sim_id,
    CONSEQUENCE = as.character(S4Vectors::mcols(pCs)$CONSEQUENCE),
    ## AA change of the bystander (for ESM1b weighting; NA for non-coding).
    GENEID      = as.character(S4Vectors::mcols(pCs)$GENEID),
    PROTEINLOC  = vapply(S4Vectors::mcols(pCs)$PROTEINLOC,
                         function(x) if (length(x)) as.integer(x[[1]]) else NA_integer_, integer(1)),
    REFAA       = as.character(S4Vectors::mcols(pCs)$REFAA),
    VARAA       = as.character(S4Vectors::mcols(pCs)$VARAA),
    stringsAsFactors = FALSE
  )
  # Keep one consequence per simulated variant (predictCoding returns one row
  # per overlapping transcript; collapse to most-severe per sim_id).
  severity <- c(nonsense = 4, frameshift = 4,
                nonsynonymous = 3, synonymous = 2, not_translated = 1)
  pc_df$severity <- severity[pc_df$CONSEQUENCE]
  pc_df$severity[is.na(pc_df$severity)] <- 0
  pc_df <- pc_df %>%
    dplyr::arrange(sim_id, dplyr::desc(severity)) %>%
    dplyr::distinct(sim_id, .keep_all = TRUE)
  sims <- sims %>%
    dplyr::mutate(sim_id = seq_len(dplyr::n())) %>%
    dplyr::left_join(pc_df, by = "sim_id") %>%
    dplyr::mutate(consequence_class = dplyr::case_when(
      CONSEQUENCE %in% c("nonsense") ~ "stop",
      CONSEQUENCE %in% c("nonsynonymous") ~ "missense",
      CONSEQUENCE == "synonymous"  ~ "syn",
      TRUE                         ~ "noncoding"
    ))

  # Aggregate per gUID × tier × consequence_class
  agg <- sims %>%
    dplyr::count(gUID, tier, consequence_class, name = "n") %>%
    dplyr::mutate(col = paste("bystander", consequence_class,
                              "count", tier, sep = "_")) %>%
    dplyr::select(gUID, col, n) %>%
    tidyr::pivot_wider(names_from = col, values_from = n, values_fill = 0L)

  # Ensure full set of columns exists even if zero counts
  conseqs <- c("missense", "syn", "stop", "noncoding")
  tiers   <- c("canonical", "high", "other", "outer")
  expected <- paste("bystander", rep(conseqs, each = length(tiers)),
                    "count", rep(tiers, length(conseqs)), sep = "_")
  for (col in setdiff(expected, names(agg))) agg[[col]] <- 0L
  agg <- agg[, c("gUID", expected)]

  # Restore guides with zero bystanders
  full <- data.frame(gUID = df$gUID, stringsAsFactors = FALSE) %>%
    dplyr::left_join(agg, by = "gUID")
  for (col in expected) full[[col]][is.na(full[[col]])] <- 0L
  if (return_sims) attr(full, "sims") <- sims   # per-bystander table incl. AA change
  full
}
