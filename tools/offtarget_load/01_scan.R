#!/usr/bin/env Rscript
## Genome-wide near-cognate site count per guide: offtarget_load.qs (guide, n_near_le3).
##
## n_near_le3 = the number of sites in sacCer3, on either strand, within 3 mismatches of
## the 20-nt spacer (no indels) and next to an NGG or NAG PAM, less ONE for the guide's
## own target site. ms_final5 uses it as the ot_loose covariate (n_near_le3 > 0) and in
## the off-target confound analysis.
##
## RECONSTRUCTED 2026-11-18. The shipped table (2025_jan/data/cache/offtarget_load.qs,
## 2026-07-07) has no surviving script. The matching and PAM logic below is
## 2025_jan/R/annotation_off_target.R::find_offtargets_vmatch_pam, unchanged, with
## max_mismatch = 3 as in 2025_jan/analysis/02_qc/off_target_analysis.R.
##
## THE SUBTRACTION IS A FLAT ONE, NOT "DROP THE EXACT MATCHES", and that is the shipped
## table's own convention: score_guide(remove_exact = TRUE) deletes the FIRST exact hit
## per guide (`.I[1], by = query`), so a guide whose spacer occurs twice in the genome
## keeps the second copy as an off-target. Dropping every exact match instead gave 186
## guides (of 338,670) a count one too low -- each one a spacer with a perfect duplicate
## elsewhere, 90 of them falling from 1 to 0 and so silently losing their ot_loose flag.
## Counting all PAM-valid hits and subtracting one reproduces all 338,670 counts.
##
## Guides: every guide in the callset (build/out/cbe_df.qs), in that order. About 2-3 h
## on 16 cores; memory is small.
##
## Usage: 01_scan.R --cbe-df <cbe_df.qs> --out <offtarget_load.qs> [--cores 16] [--n 200]

suppressPackageStartupMessages({
  library(data.table)
  library(BSgenome.Scerevisiae.UCSC.sacCer3)
})

args <- commandArgs(trailingOnly = TRUE)
argv <- function(flag, default = NULL) {
  if (!(flag %in% args)) return(default)
  args[match(flag, args) + 1L]
}
CBE   <- argv("--cbe-df")
OUT   <- argv("--out")
CORES <- as.integer(argv("--cores", "16"))
N     <- as.integer(argv("--n", NA_character_))
if (is.null(CBE) || is.null(OUT)) stop("--cbe-df and --out are required", call. = FALSE)

guides <- qs2::qs_read(CBE)$guide
stopifnot(length(guides) > 0, !anyNA(guides), !anyDuplicated(guides),
          all(nchar(guides) == 20L))
if (!is.na(N)) guides <- head(guides, N)

genome    <- Biostrings::getSeq(BSgenome.Scerevisiae.UCSC.sacCer3,
                                GenomeInfoDb::seqnames(BSgenome.Scerevisiae.UCSC.sacCer3))
rc_genome <- Biostrings::reverseComplement(genome)
PAM_LEN   <- 3L
is_valid_pam <- function(seq) grepl("^[ACGT]GG$|^[ACGT]AG$", seq)

## Sites within <= 3 mismatches with a valid PAM, less one for the on-target site.
count_near <- function(guide) {
  gd <- Biostrings::DNAString(guide)
  glen <- nchar(guide)
  n <- 0L
  for (strand in 1:2) {
    seqs <- if (strand == 1L) genome else rc_genome
    hits <- Biostrings::vmatchPattern(gd, seqs, max.mismatch = 3, with.indels = FALSE)
    for (chr in names(hits)) {
      h <- hits[[chr]]
      if (length(h) == 0L) next
      h <- h[start(h) + glen + PAM_LEN - 1L <= nchar(seqs[[chr]])]
      if (length(h) == 0L) next
      pam <- as.character(Biostrings::Views(seqs[[chr]],
               IRanges::IRanges(start = start(h) + glen, width = PAM_LEN)))
      n <- n + sum(is_valid_pam(pam))
    }
  }
  max(n - 1L, 0L)
}

t0 <- Sys.time()
n_near <- unlist(parallel::mclapply(guides, count_near, mc.cores = CORES))
stopifnot(length(n_near) == length(guides), !anyNA(n_near))

out <- data.table(guide = guides, n_near_le3 = as.integer(n_near))
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
qs2::qs_save(out, OUT)
cat(sprintf("[offtarget_load] %s guides, %s with >= 1 near site, %.0f min -> %s\n",
            format(nrow(out), big.mark = ","), format(sum(out$n_near_le3 > 0), big.mark = ","),
            as.numeric(difftime(Sys.time(), t0, units = "mins")), OUT))
