find_offtargets_vmatch_pam <- function(genome_set, guides,
                                      seed_length = 12,
                                      pam_length = 3,
                                      max_mismatch = 1,
                                      cores = 4) {
  is_valid_pam <- function(seq) {
    grepl("^[ACGT]GG$|^[ACGT]AG$", seq)
  }

  rc_genome_set <- Biostrings::reverseComplement(genome_set)

  worker <- function(guide) {
    guide_dna <- Biostrings::DNAString(guide)
    guide_len <- nchar(guide_dna)

    hits_pos <- Biostrings::vmatchPattern(guide_dna, genome_set,
                              max.mismatch = max_mismatch,
                              with.indels = FALSE)
    hits_neg <- Biostrings::vmatchPattern(guide_dna, rc_genome_set,
                              max.mismatch = max_mismatch,
                              with.indels = FALSE)

    process_hits <- function(hits, seq_set, strand) {
      res <- lapply(names(hits), function(chr) {
        hits_chr <- hits[[chr]]
        if (length(hits_chr) == 0) return(NULL)

        chr_len <- nchar(seq_set[[chr]])

        pam_end <- start(hits_chr) + guide_len + pam_length - 1
        in_bounds <- pam_end <= chr_len
        hits_chr <- hits_chr[in_bounds]
        if (length(hits_chr) == 0) return(NULL)

        targets   <- as.character(Biostrings::Views(seq_set[[chr]], hits_chr))
        pam_start <- start(hits_chr) + guide_len
        pam_ranges <- IRanges::IRanges(start = pam_start, width = pam_length)
        pam_seq    <- as.character(Biostrings::Views(seq_set[[chr]], pam_ranges))
        keep <- is_valid_pam(pam_seq)
        if (!any(keep)) return(NULL)

        targets   <- targets[keep]
        pam_seq   <- pam_seq[keep]
        hits_chr  <- hits_chr[keep]

        positions <- if (strand == "+") {
          start(hits_chr)
        } else {
          nchar(genome_set[[chr]]) - end(hits_chr) + 1
        }

        start_seed <- guide_len - seed_length + 1
        query_seed  <- substr(guide, start_seed, guide_len)
        target_seed <- substr(targets, start_seed, guide_len)

        seed_mismatches <- mapply(function(q, t) {
          sum(strsplit(q, "")[[1]] != strsplit(t, "")[[1]])
        }, query_seed, target_seed)

        data.table::data.table(
          query           = guide,
          chrom           = chr,
          position        = positions,
          target          = targets,
          strand          = strand,
          seed_mismatches = seed_mismatches,
          pam             = pam_seq
        )
      })
      res <- Filter(Negate(is.null), res)
      if (length(res) == 0) return(data.table::data.table())
      data.table::rbindlist(res)
    }

    res_pos <- process_hits(hits_pos, genome_set,    "+")
    res_neg <- process_hits(hits_neg, rc_genome_set, "-")
    rbind(res_pos, res_neg)
  }

  res_list <- parallel::mclapply(guides, worker, mc.cores = cores)
  res_list <- Filter(function(x) nrow(x) > 0, res_list)
  if (length(res_list) == 0) return(data.table::data.table())
  data.table::rbindlist(res_list)
}

score_guide <- function(dt, seed_mismatch_weight = 2, remove_exact = FALSE) {
  if (remove_exact) {
    exact_idx <- dt[seed_mismatches == 0, .I[1], by = query]$V1
    dt        <- dt[-exact_idx]
  }
  dt[, mismatch_penalty := seed_mismatch_weight ^ seed_mismatches]
  dt[, hit_score        := 1 / mismatch_penalty]
  dt[, .(
    n_offtargets    = .N,
    offtarget_score = sum(hit_score)
  ), by = query]
}
