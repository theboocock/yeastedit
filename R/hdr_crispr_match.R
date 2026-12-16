#!/usr/bin/env Rscript
# Match base-editor variants to HDR-engineerable guides from the sibling
# coupled_CRISPR_redesign_2026 project.
#
# Designed for a subset of full_export (debug-friendly), but the per-chrom
# query pattern scales to the whole table — caller decides what to pass in.
#
# Usage (interactive): load via devtools::load_all(".") or
#   source("R/crispr_match.R") then:
#   subset_df <- full_export$df[which(full_export$df$significant)[1:200], ]
#   hits <- find_crispr_engineerable(subset_df)
#
# Input requirements on `df`: columns `gUID`, `seqnames` (or `chr`),
# `vcf_id` (list-col, char), `gene_aa_id` (list-col, char or NA).

suppressPackageStartupMessages({
  library(data.table)
  library(qs2)
})

## The per-chrom lookups belong to the sibling coupled_CRISPR_redesign_2026 project, which
## is NOT part of this package and whose location is a property of the machine. It used to
## be one developer's absolute path, which meant the function silently returned nothing on
## every other machine: the loop below only messages "[skip] no lookup for <chr>" when a
## file is absent, so a missing directory looked exactly like a variant set with no hits.
## Name the directory with YEASTEDIT_CRISPR_LOOKUPS, or pass lookup_dir= explicitly.
CRISPR_LOOKUP_DIR <- Sys.getenv("YEASTEDIT_CRISPR_LOOKUPS", "")

#' Find HDR-engineerable guides for a set of base-editor variants.
#'
#' @param df  data.frame / data.table subset of full_export$df. Must contain
#'   `gUID`, a chrom column (`seqnames` or `chr`), and at least one of
#'   `vcf_id` (list-col) or `gene_aa_id` (list-col).
#' @param lookup_dir Directory holding per-chrom .qs lookups.
#' @param levels Which match levels to attempt: any of "snp", "aa_exact",
#'   "aa_position". Default: snp + aa_exact.
#' @param nthreads qs2 read threads.
#' @return data.table with one row per (input gUID, level, matched crispr eUID).
#'   Columns: gUID_be, chrom, level, key, eUID_crispr, n_edit_bases_crispr,
#'   n_aa_changes_crispr, is_clean_snp, is_clean_aa.
find_crispr_engineerable <- function(df,
                                     lookup_dir = CRISPR_LOOKUP_DIR,
                                     levels = c("snp", "aa_exact"),
                                     nthreads = 4L) {
  ## Fail loudly rather than return an empty table: see the note on CRISPR_LOOKUP_DIR.
  if (!nzchar(lookup_dir) || !dir.exists(lookup_dir))
    stop("find_crispr_engineerable(): no CRISPR lookup directory.\n",
         "  Set YEASTEDIT_CRISPR_LOOKUPS to the per-chrom lookup directory of the\n",
         "  coupled_CRISPR_redesign_2026 project, or pass lookup_dir= explicitly.\n",
         "  Looked for: ", if (nzchar(lookup_dir)) lookup_dir else "<unset>",
         call. = FALSE)

  dt <- as.data.table(df)
  chrom_col <- if ("seqnames" %in% names(dt)) "seqnames"
               else if ("chr" %in% names(dt)) "chr"
               else stop("df must have `seqnames` or `chr`")
  dt[, .chrom := as.character(get(chrom_col))]

  has_vcf <- "vcf_id"     %in% names(dt) && "snp"      %in% levels
  has_aa  <- "gene_aa_id" %in% names(dt) && ("aa_exact" %in% levels ||
                                              "aa_position" %in% levels)
  if (!has_vcf && !has_aa) stop("nothing to match: no vcf_id/gene_aa_id columns")

  chroms <- unique(dt$.chrom)
  results <- vector("list", length(chroms))

  for (i in seq_along(chroms)) {
    ch <- chroms[i]
    path <- file.path(lookup_dir, paste0(ch, ".qs"))
    if (!file.exists(path)) {
      message(sprintf("  [skip] no lookup for %s", ch))
      next
    }
    message(sprintf("  [%s] loading lookup ...", ch))
    lk <- qs2::qs_read(path, nthreads = nthreads)

    sub <- dt[.chrom == ch]
    parts <- list()

    if (has_vcf) {
      q <- sub[, .(gUID_be = gUID, key = unlist(vcf_id)),
               by = .I][, .I := NULL][!is.na(key)]
      if (nrow(q)) {
        m <- lk$snp_df[q, on = "key", nomatch = NULL,
                       allow.cartesian = TRUE]
        if (nrow(m)) parts$snp <- m[, .(gUID_be, chrom = ch, level = "snp",
                                       key, eUID_crispr = eUID)]
      }
    }

    if (has_aa && "aa_exact" %in% levels) {
      q <- sub[, .(gUID_be = gUID,
                   key = unlist(lapply(gene_aa_id, function(x) {
                     if (is.null(x) || (length(x) == 1L && is.na(x[[1]]))) character(0)
                     else as.character(x)
                   }))),
               by = .I][, .I := NULL]
      q <- q[nzchar(key)]
      if (nrow(q)) {
        m <- lk$prot_df_allele[q, on = "key", nomatch = NULL,
                               allow.cartesian = TRUE]
        if (nrow(m)) parts$aa_exact <- m[, .(gUID_be, chrom = ch,
                                             level = "aa_exact",
                                             key, eUID_crispr = eUID)]
      }
    }

    if (has_aa && "aa_position" %in% levels &&
        "gene_aa_id_no_allele" %in% names(dt)) {
      q <- sub[, .(gUID_be = gUID,
                   key = unlist(lapply(gene_aa_id_no_allele, function(x) {
                     if (is.null(x) || (length(x) == 1L && is.na(x[[1]]))) character(0)
                     else as.character(x)
                   }))),
               by = .I][, .I := NULL]
      q <- q[nzchar(key)]
      if (nrow(q)) {
        m <- lk$prot_df_no_allele[q, on = "key", nomatch = NULL,
                                  allow.cartesian = TRUE]
        if (nrow(m)) parts$aa_position <- m[, .(gUID_be, chrom = ch,
                                                level = "aa_position",
                                                key, eUID_crispr = eUID)]
      }
    }

    if (length(parts)) {
      out <- rbindlist(parts)
      # Recompute cleanness on the fly from the lookup tables themselves —
      # lk$edit_meta has a known upstream bug where n_aa_changes can disagree
      # with the row counts in prot_df_allele. Fix upstream eventually.
      snp_counts <- as.data.table(lk$snp_df)[, .(n_edit_bases_crispr = .N), by = eUID]
      aa_counts  <- as.data.table(lk$prot_df_allele)[, .(n_aa_changes_crispr = .N), by = eUID]
      out <- merge(out, snp_counts, by.x = "eUID_crispr", by.y = "eUID", all.x = TRUE)
      out <- merge(out, aa_counts,  by.x = "eUID_crispr", by.y = "eUID", all.x = TRUE)
      out[is.na(n_edit_bases_crispr),  n_edit_bases_crispr  := 0L]
      out[is.na(n_aa_changes_crispr),  n_aa_changes_crispr  := 0L]
      # Single cleanness flag: exactly 1 base edit in the CRISPR design.
      # Implies clean AA on aa_exact rows (1 base ⟹ ≤1 AA change, and the
      # query row exists in prot_df_allele so it's exactly 1).
      out[, is_clean := n_edit_bases_crispr == 1L]
      results[[i]] <- out
    }
    rm(lk); gc(verbose = FALSE)
  }

  out <- rbindlist(results, use.names = TRUE, fill = TRUE)

  # Per-pair equivalence flags computed once, kept separate from the long
  # hits table to avoid replicating pair-level fields across all match rows.
  pair_meta <- data.table()
  if (nrow(out)) {
    be_n_aa <- vapply(dt$gene_aa_id, function(x) {
      if (is.null(x) || (length(x) == 1L && is.na(x[[1]]))) 0L else length(x)
    }, integer(1))
    be_counts <- data.table(gUID_be         = dt$gUID,
                            n_edit_bases_be = lengths(dt$vcf_id),
                            n_aa_changes_be = be_n_aa)

    snp_matched <- out[level == "snp",
                       .(n_matched_bases = uniqueN(key)),
                       by = .(gUID_be, eUID_crispr)]
    aa_matched  <- out[level == "aa_exact",
                       .(n_matched_aa = uniqueN(key)),
                       by = .(gUID_be, eUID_crispr)]

    pair_meta <- unique(out[, .(gUID_be, eUID_crispr,
                                n_edit_bases_crispr, n_aa_changes_crispr,
                                is_clean)])
    pair_meta <- merge(pair_meta, be_counts,   by = "gUID_be", all.x = TRUE)
    pair_meta <- merge(pair_meta, snp_matched, by = c("gUID_be", "eUID_crispr"), all.x = TRUE)
    pair_meta <- merge(pair_meta, aa_matched,  by = c("gUID_be", "eUID_crispr"), all.x = TRUE)
    pair_meta[is.na(n_matched_bases), n_matched_bases := 0L]
    pair_meta[is.na(n_matched_aa),    n_matched_aa    := 0L]
    pair_meta[, same_edit_snp := n_matched_bases > 0L &
                                  n_matched_bases == n_edit_bases_be &
                                  n_matched_bases == n_edit_bases_crispr]
    pair_meta[, same_edit_aa  := n_matched_aa > 0L &
                                  n_matched_aa == n_aa_changes_be &
                                  n_matched_aa == n_aa_changes_crispr]
    setcolorder(pair_meta, c("gUID_be", "eUID_crispr",
                             "n_edit_bases_be", "n_edit_bases_crispr", "n_matched_bases",
                             "n_aa_changes_be", "n_aa_changes_crispr", "n_matched_aa",
                             "is_clean", "same_edit_snp", "same_edit_aa"))
  }

  setcolorder(out, c("gUID_be", "chrom", "level", "key", "eUID_crispr",
                     "n_edit_bases_crispr", "n_aa_changes_crispr", "is_clean"))
  list(hits = out[], pairs = pair_meta[])
}

#' Per-BE-variant engineerability rollup.
#'
#' One row per input BE gUID with booleans:
#'   engineerable_snp — at least one CRISPR design reproduces the BE edit
#'                      exactly at the base level.
#'   engineerable_aa  — at least one CRISPR design reproduces the BE edit
#'                      exactly at the AA level.
#'   engineerable_any — engineerable_snp | engineerable_aa.
#' Plus counts of distinct CRISPR eUIDs that achieve each, and example eUIDs.
engineerable_be <- function(res, df = NULL) {
  # Accept either find_crispr_engineerable() return list, or a bare pairs dt.
  pairs <- if (is.list(res) && !is.data.frame(res) && "pairs" %in% names(res)) res$pairs
           else as.data.table(res)
  if (!nrow(pairs)) {
    base <- if (!is.null(df)) data.table(gUID_be = unique(as.data.table(df)$gUID))
            else data.table(gUID_be = character(0))
  } else {
    pairs <- unique(pairs[, .(gUID_be, eUID_crispr,
                              same_edit_snp, same_edit_aa, is_clean)])
    # Best-pick precedence: SNP-exact > clean-AA > any-AA.
    pick_best <- function(eu, ssnp, saa, clean) {
      if (any(ssnp))        return(list(eUID = eu[ssnp][1],        level = "snp"))
      if (any(saa & clean)) return(list(eUID = eu[saa & clean][1], level = "aa_clean"))
      if (any(saa))         return(list(eUID = eu[saa][1],         level = "aa"))
      list(eUID = NA_character_, level = NA_character_)
    }
    base <- pairs[, {
      b <- pick_best(eUID_crispr, same_edit_snp, same_edit_aa, is_clean)
      .(
        engineerable_snp = any(same_edit_snp, na.rm = TRUE),
        engineerable_aa  = any(same_edit_aa,  na.rm = TRUE),
        n_eUIDs_snp       = uniqueN(eUID_crispr[same_edit_snp]),
        n_eUIDs_aa        = uniqueN(eUID_crispr[same_edit_aa]),
        n_eUIDs_aa_clean  = uniqueN(eUID_crispr[same_edit_aa & is_clean]),
        eUIDs_snp         = list(unique(eUID_crispr[same_edit_snp])),
        eUIDs_aa          = list(unique(eUID_crispr[same_edit_aa])),
        eUIDs_aa_clean    = list(unique(eUID_crispr[same_edit_aa & is_clean])),
        best_eUID         = b$eUID,
        best_level        = b$level
      )
    }, by = gUID_be]
    base[, engineerable_any := engineerable_snp | engineerable_aa]
  }

  if (!is.null(df)) {
    all_be <- data.table(gUID_be = unique(as.data.table(df)$gUID))
    base <- merge(all_be, base, by = "gUID_be", all.x = TRUE)
    base[is.na(engineerable_snp), engineerable_snp := FALSE]
    base[is.na(engineerable_aa),  engineerable_aa  := FALSE]
    base[is.na(engineerable_any), engineerable_any := FALSE]
    base[is.na(n_eUIDs_snp),      n_eUIDs_snp      := 0L]
    base[is.na(n_eUIDs_aa),       n_eUIDs_aa       := 0L]
    base[is.na(n_eUIDs_aa_clean), n_eUIDs_aa_clean := 0L]
    null_snp <- vapply(base$eUIDs_snp,       is.null, logical(1))
    null_aa  <- vapply(base$eUIDs_aa,        is.null, logical(1))
    null_aac <- vapply(base$eUIDs_aa_clean,  is.null, logical(1))
    if (any(null_snp)) base$eUIDs_snp[null_snp]            <- list(character(0))
    if (any(null_aa))  base$eUIDs_aa[null_aa]              <- list(character(0))
    if (any(null_aac)) base$eUIDs_aa_clean[null_aac]       <- list(character(0))
    # best_eUID / best_level already NA from left-join; leave as NA for misses
  }
  base[]
}

#' Per-input-gUID rollup: number of CRISPR guides at each level / cleanness.
summarise_crispr_matches <- function(hits) {
  if (!nrow(hits)) return(data.table(gUID_be = character(0)))
  dcast(hits[, .(n = uniqueN(eUID_crispr)),
             by = .(gUID_be, level)],
        gUID_be ~ level, value.var = "n", fill = 0L)
}

#sub <- cbe_full_export$df[1:500, ]
#hits <- find_crispr_engineerable(sub, levels = c("snp", "aa_exact"))
#roll <- summarise_crispr_matches(hits)

#eng <- engineerable_be(hits, df = sub)
