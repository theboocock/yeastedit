# Depends on: stack_fill() — available via devtools::load_all()

augment_30bp <- function(x) {
  x$gstrand <- data.table::tstrsplit(x$gUID, "_")[[4]]
  x$g30 <- rep("", length(x$repTempRef))
  x$g30[x$gstrand == "+"] <- as.character(Biostrings::subseq(x$repTempRef[x$gstrand == "+"], 21, 50))
  x$g30[x$gstrand == "-"] <- as.character(Biostrings::subseq(Biostrings::reverseComplement(x$repTempRef[x$gstrand == "-"]), 22, 51))
  x$g30 <- Biostrings::DNAStringSet(x$g30)
  names(x$g30) <- x$gUID
  x
}

canonicalize_otable_coding_annotations <- function(coding_df) {
  annot_result <- annotated_be_coding(as.data.frame(coding_df))
  annot_cols <- c(
    "gUID", "GENEID", "ALIAS", "REFAA", "VARAA", "REFCODON", "VARCODON",
    "dubious", "CONSEQUENCE", "conflict_status", "variant_type",
    "nearest_GENEID", "nearest_dist", "nearest_tss_dist", "nearest_tss_signed_dist",
    "nearest_exon_dist",
    "noncoding_class", "n_candidate_genes", "n_overlapping_genes",
    "n_promoter_candidate_genes", "n_five_prime_utr_genes", "n_three_prime_utr_genes",
    "n_five_prime_utr_hits", "has_multiple_candidates",
    "POSAA.delta", "REFAA.delta", "VARAA.delta", "PROTEINLOC"
  )

  annot_df <- annot_result$df %>%
    dplyr::select(dplyr::any_of(annot_cols))

  overwrite_cols <- setdiff(names(annot_df), "gUID")

  out <- coding_df %>%
    dplyr::select(-dplyr::any_of(overwrite_cols)) %>%
    dplyr::left_join(annot_df, by = "gUID")

  attr(out, "conflict_raw") <- annot_result$conflict_raw
  out
}

harmonize_aat_coding_annotations <- function(aaT, coding_reannotated) {
  annot_cols <- c(
    "gUID", "GENEID", "ALIAS", "REFAA", "VARAA", "REFCODON", "VARCODON",
    "dubious", "CONSEQUENCE", "conflict_status", "variant_type",
    "nearest_GENEID", "nearest_dist", "nearest_tss_dist", "nearest_tss_signed_dist",
    "nearest_exon_dist",
    "noncoding_class", "n_candidate_genes", "n_overlapping_genes",
    "n_promoter_candidate_genes", "n_five_prime_utr_genes", "n_three_prime_utr_genes",
    "n_five_prime_utr_hits", "has_multiple_candidates",
    "POSAA.delta", "REFAA.delta", "VARAA.delta", "PROTEINLOC"
  )

  annot_df <- coding_reannotated %>%
    dplyr::select(dplyr::any_of(annot_cols))

  overwrite_cols <- setdiff(names(annot_df), "gUID")

  aaT %>%
    dplyr::select(-dplyr::any_of(overwrite_cols)) %>%
    dplyr::left_join(annot_df, by = "gUID")
}

canonicalize_aat_annotation_schema <- function(aaT) {
  if (!"variant_type" %in% names(aaT)) {
    aaT$variant_type <- NA_character_
  }
  if (!"conflict_status" %in% names(aaT)) {
    aaT$conflict_status <- NA_character_
  }
  if (!"nearest_GENEID" %in% names(aaT)) {
    aaT$nearest_GENEID <- NA_character_
  }
  if (!"nearest_dist" %in% names(aaT)) {
    aaT$nearest_dist <- NA_integer_
  }
  if (!"nearest_tss_dist" %in% names(aaT)) {
    aaT$nearest_tss_dist <- NA_real_
  }
  if (!"nearest_tss_signed_dist" %in% names(aaT)) {
    aaT$nearest_tss_signed_dist <- NA_real_
  }
  if (!"noncoding_class" %in% names(aaT)) {
    aaT$noncoding_class <- NA_character_
  }
  if (!"n_candidate_genes" %in% names(aaT)) {
    aaT$n_candidate_genes <- 0L
  }
  if (!"n_overlapping_genes" %in% names(aaT)) {
    aaT$n_overlapping_genes <- 0L
  }
  if (!"n_promoter_candidate_genes" %in% names(aaT)) {
    aaT$n_promoter_candidate_genes <- 0L
  }
  if (!"n_five_prime_utr_genes" %in% names(aaT)) {
    aaT$n_five_prime_utr_genes <- 0L
  }
  if (!"n_three_prime_utr_genes" %in% names(aaT)) {
    aaT$n_three_prime_utr_genes <- 0L
  }
  if (!"has_multiple_candidates" %in% names(aaT)) {
    aaT$has_multiple_candidates <- FALSE
  }

  noncoding_rows <- aaT$CONSEQUENCE %in% c("non-coding", "noncoding")
  randomer_rows  <- aaT$CONSEQUENCE %in% "randomer"
  coding_rows    <- !(noncoding_rows | randomer_rows)

  aaT$variant_type[coding_rows & is.na(aaT$variant_type)] <- "coding"
  aaT$variant_type[noncoding_rows] <- "noncoding"
  aaT$variant_type[randomer_rows]  <- "control"

  aaT$conflict_status[is.na(aaT$conflict_status)] <- "none"
  aaT$nearest_GENEID[noncoding_rows & is.na(aaT$nearest_GENEID)] <- aaT$GENEID[noncoding_rows & is.na(aaT$nearest_GENEID)]

  aaT
}

#' Load just the array manifest — twist order and rguide names.
#'
#' Cheap alternative to \code{load_otable()} when only the on-array guide
#' list and rguide names are needed (e.g. for \code{load_screen_stats()}).
#' Skips the expensive \code{annotated_be_coding()} pipeline entirely.
#'
#' @return list(twist_order, rguides)
load_array_manifest <- function(
  otable_path = "data/arrays/BE_array_101624.qs",
  twist_path  = "data/twist_order_oct18.tsv"
) {
  twist_order <- readr::read_tsv(twist_path, show_col_types = FALSE)
  otableLong  <- qs2::qs_read(otable_path, nthreads = 4)
  
  rguides     <- otableLong$rguides$rguides$guide
  rguides     <- rguides[rguides %in% twist_order$name]
  
  # Analytical targeting guides: union of coding, non-coding, and randomers
  randomer_guides <- NULL
  if ("CBE.rndmer" %in% names(otableLong)) {
    if ("nc.edits" %in% names(otableLong$CBE.rndmer) &&
        !is.null(otableLong$CBE.rndmer$nc.edits)) {
      randomer_guides <- as.character(otableLong$CBE.rndmer$nc.edits$guide)
    } else if ("nc" %in% names(otableLong$CBE.rndmer) &&
               !is.null(otableLong$CBE.rndmer$nc)) {
      randomer_guides <- as.character(otableLong$CBE.rndmer$nc$guide)
    }
  }

  targeting_guides <- unique(c(
    as.character(otableLong$CBE$c.edits$guide),
    as.character(otableLong$CBE$nc.edits$guide),
    randomer_guides
  ))
  
  # Ensure they were actually in the twist order
  targeting_guides <- targeting_guides[targeting_guides %in% twist_order$name]

  randomer_rows <- NULL
  if ("CBE.rndmer" %in% names(otableLong) &&
      (
        ("nc.edits" %in% names(otableLong$CBE.rndmer) &&
         !is.null(otableLong$CBE.rndmer$nc.edits) &&
         nrow(otableLong$CBE.rndmer$nc.edits) > 0L) ||
        ("nc" %in% names(otableLong$CBE.rndmer) &&
         !is.null(otableLong$CBE.rndmer$nc) &&
         nrow(otableLong$CBE.rndmer$nc) > 0L)
      )) {
    randomer_rows <- if ("nc.edits" %in% names(otableLong$CBE.rndmer) &&
                         !is.null(otableLong$CBE.rndmer$nc.edits) &&
                         nrow(otableLong$CBE.rndmer$nc.edits) > 0L) {
      otableLong$CBE.rndmer$nc.edits
    } else {
      otableLong$CBE.rndmer$nc
    }
    randomer_rows$CONSEQUENCE <- as.factor("randomer")
    randomer_rows <- augment_30bp(randomer_rows)
    randomer_rows <- data.frame(randomer_rows[, -1])
    randomer_rows <- randomer_rows[randomer_rows$guide %in% twist_order$name, , drop = FALSE]
  }
  
  list(
    twist_order      = twist_order, 
    rguides          = rguides, 
    targeting_guides = targeting_guides,
    randomer_rows    = randomer_rows
  )
}


load_otable <- function(
  otable_path = "data/arrays/BE_array_101624.qs",
  twist_path  = "data/twist_order_oct18.tsv",
  screen_dir = "data/121725_BE",
  nc_nearest_path = file.path(screen_dir, "CBE_nc_nearest.RDS"),
  coding_cache_path = ye_cache("otable_variant_reannotated.qs"),
  use_coding_cache = TRUE
) {
  twist_order <- readr::read_tsv(twist_path)

  otableLong.full <- qs2::qs_read(otable_path, nthreads = 48)

  array_guides <- data.frame(guides = attr(otableLong.full, "uguides"))

  on_array <- array_guides[array_guides$guides %in% twist_order$name, ]

  guides <- unlist(c(
    as.vector(otableLong.full$CBE$c.edits$guide),
    as.vector(otableLong.full$CBE$nc.edits$guide),
    as.vector(otableLong.full$rguides$rguides)
  ))
  names(guides) <- NULL

  otableLong <- otableLong.full
  attr(otableLong, "uguides") <- guides
  attr(otableLong, "utemps")  <- ""
  attr(otableLong, "struct")  <- "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGGTGCTTTTTTTGTTTTTTATGTCT"

  if (!file.exists(nc_nearest_path)) {
    stop("Noncoding nearest-gene RDS not found: ", nc_nearest_path, call. = FALSE)
  }
  ng <- readRDS(nc_nearest_path)
  eg <- unique(otableLong$CBE$c$GENEID[otableLong$CBE$c$essential])
  dg <- unique(otableLong$CBE$c$GENEID[otableLong$CBE$c$dubious])

  otableLong$CBE$nc$GENEID     <- ng$nearest_gene
  otableLong$CBE$nc$essential  <- otableLong$CBE$nc$GENEID %in% eg
  otableLong$CBE$nc$dubious    <- otableLong$CBE$nc$GENEID %in% dg
  otableLong$CBE$nc$CONSEQUENCE          <- as.factor("non-coding")
  otableLong$CBE.rndmer$nc$CONSEQUENCE   <- as.factor("randomer")
  otableLong$CBE.rndmer$nc               <- augment_30bp(otableLong$CBE.rndmer$nc)

  aaT <- stack_fill(data.frame(otableLong$CBE$c[, -1]), data.frame(otableLong$CBE$nc[, -1]), factor_mode = "union")
  aaT <- stack_fill(aaT, data.frame(otableLong$CBE.rndmer$nc[, -1]), factor_mode = "union")
  aaT$pos <- as.numeric(data.table::tstrsplit(aaT$gEdit, ":")[[2]])
  aaT$chr  <- (data.table::tstrsplit(aaT$gEdit, ":")[[1]])
  aaT$proveanEffects_min <- sapply(aaT$proveanEffects, function(x) min(x, na.rm = T))
  aaT$proveanEffects_min[!is.finite(aaT$proveanEffects_min)] <- NA

  coding_reannotated <- NULL
  if (use_coding_cache && file.exists(coding_cache_path)) {
    message("Loading cached variant annotations: ", coding_cache_path)
    coding_reannotated <- qs2::qs_read(coding_cache_path)
  } else {
    message("Reannotating coding and noncoding guide rows in aaT with annotated_be_coding()")
    variant_gids <- unique(c(otableLong$CBE$c$gUID, otableLong$CBE$nc$gUID))
    variant_rows <- aaT$gUID %in% variant_gids
    coding_reannotated <- canonicalize_otable_coding_annotations(aaT[variant_rows, , drop = FALSE])
    if (use_coding_cache) {
      dir.create(dirname(coding_cache_path), recursive = TRUE, showWarnings = FALSE)
      qs2::qs_save(coding_reannotated, coding_cache_path)
      message("Saved cached variant annotations: ", coding_cache_path)
    }
  }
  aaT <- harmonize_aat_coding_annotations(aaT, coding_reannotated)
  aaT <- canonicalize_aat_annotation_schema(aaT)

  rguide_names <- otableLong$rguides$rguides$guide[otableLong$rguides$rguides$guide %in% twist_order$name]
  twist_order  <- twist_order[twist_order$name %in% c(aaT$guide, rguide_names), ]
  aaT          <- aaT[aaT$guide %in% twist_order$name, ]

  list(otableLong = otableLong, aaT = aaT, twist_order = twist_order)
}
