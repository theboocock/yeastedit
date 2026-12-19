#' Build an aaT-like export table for all possible CBE guides.
#'
#' Reads the full guide design from `data/CBE_GUIDES/CBE_filtered.qs`, treats it
#' as an aaT-like table, re-runs `annotated_be_coding()` so coding annotations are
#' consistent with the main pipeline, then left-joins universal guide-level
#' annotations when available.
#'
#' The result is cached because `predictCoding()` is expensive.
#'
#' @param targeting_guides Optional character vector of guides present in the
#'   analytical targeting design. If omitted, it is loaded from
#'   \code{load_array_manifest()}.
#' @return A data.frame suitable for downstream tool exporters.
load_full_guide_table <- function(
  guides_path = file.path("data", "CBE_GUIDES", "CBE_filtered.qs"),
  randomer_rows = NULL,
  include_randomers = TRUE,
  targeting_guides = NULL
) {
  manifest <- NULL
  if ((isTRUE(include_randomers) && is.null(randomer_rows)) || is.null(targeting_guides)) {
    manifest <- load_array_manifest()
  }
  if (isTRUE(include_randomers) && is.null(randomer_rows)) {
    randomer_rows <- manifest$randomer_rows
  }
  if (is.null(targeting_guides)) {
    targeting_guides <- manifest$targeting_guides
  }

  raw_guides <- qs2::qs_read(guides_path)
  full_guides <- normalize_full_cbe_guides(raw_guides)
  if (isTRUE(include_randomers)) {
    full_guides <- append_randomer_rows(full_guides, randomer_rows = randomer_rows)
  }
  full_guides$is_targeting_guide <- full_guides$guide %in% targeting_guides
  full_guides %>%
    dplyr::distinct(guide, .keep_all = TRUE)
}

#' Load or rebuild the full CBE export table.
#'
#' Wraps \code{load_full_cbe_export_table} (base guide annotations) and
#' \code{refresh_full_cbe_export_table} (all annotation joins) behind a
#' single cache-aware entry point. If \code{cache_path} exists it is returned
#' immediately; otherwise all annotation sources are auto-loaded and the table
#' is rebuilt and saved.
#'
#' @param screen_stats  Output of \code{load_screen_stats()} — experimental
#'   fitness data joined into the full table via \code{merge_experimental_data_into_full}.
#' @param cache_path    Where to read/write the cached result.
#' @param force_rebuild Ignore existing cache and always rebuild.
#' @param rerun_internals Ignore the cached full export and rerun the
#'   downstream annotation joins as if \code{cache_path} had been deleted,
#'   while still reusing the cached base export when available.
#' @return Named list with \code{$df} plus sidecar objects such as
#'   \code{$variant_lookups}, \code{$conflict_raw}, and \code{$long_tables}.
load_cbe_full_export <- function(
  cache_path    = ye_cache("cbe_full_export.qs"),
  force_rebuild = FALSE,
  rerun_internals = FALSE,
  randomer_rows = NULL,
  rguides       = NULL,
  targeting_guides = NULL
) {
  base_cache_path <- ye_cache("annotation_base.qs")
  efficiency_flags_path <- guide_efficiency_flags_path()
  crispr_scores_path <- crispr_tool_scores_path()

  # Stale if base is newer OR if ML flags / PWM Δ cache are newer than the full join
  ## PWM delta is a variant annotation (a motif score difference between REF and
  ## ALT), so it is yeastannot's cache, not yeastedit's. It is read here only
  ## because the callset is where the join happens.
  pwm_cache_path <- yeastannot::ya_cache("pwm_delta_mnv.qs")
  esm1b_scan_path <- "results/esm1b/esm1b_proteome_scan.tsv"
  stale <- is_cache_stale(cache_path, base_cache_path) ||
           is_cache_stale(cache_path, efficiency_flags_path) ||
           is_cache_stale(cache_path, crispr_scores_path) ||
           is_cache_stale(cache_path, pwm_cache_path) ||
           is_cache_stale(cache_path, esm1b_scan_path)

  if (!force_rebuild && !rerun_internals && !stale) {
    message("Loading full export cache: ", cache_path)
    full_export <- as_full_export_container(qs2::qs_read(cache_path))
    long_tables <- load_long_tables(list())
    if (length(long_tables) > 0L) {
      full_export$long_tables <- long_tables
    }
    return(full_export)
  }

  if (force_rebuild) {
    message("Rebuilding full export table from base annotations...")
  } else if (rerun_internals) {
    message("Rerunning full export internals from cached base export...")
  } else {
    message("Rebuilding full export table...")
  }
  manifest <- NULL
  if (is.null(randomer_rows) || is.null(rguides) || is.null(targeting_guides)) {
    manifest <- load_array_manifest()
  }
  if (is.null(randomer_rows)) {
    randomer_rows <- manifest$randomer_rows
  }
  if (is.null(rguides)) {
    rguides <- manifest$rguides
  }
  if (is.null(targeting_guides)) {
    targeting_guides <- manifest$targeting_guides
  }

  base_cache_path <- ye_cache("annotation_base.qs")
  full_export     <- load_full_cbe_export_table(randomer_rows = randomer_rows,
                                                targeting_guides = targeting_guides,
                                                cache_path    = base_cache_path,
                                                refresh_cache = force_rebuild)

  blosum_long              <- load_blosum()
  esm_screen               <- load_esm(full_table = full_export, preset = "proteome_scan")
  esm1b_screen             <- tryCatch(load_esm1b(full_table = full_export),
                                       error = function(e) { message("esm1b skipped: ", conditionMessage(e)); NULL })
  interpro                 <- load_interpro()
  allele_frequencies       <- load_yeast_af(full_table = full_export)
  ensure_yeast_variant_annotation_caches()
  yeast_var_annot          <- load_yeast_variant_annotations(full_table = full_export)
  mutfunc                  <- load_mutfunc(full_table = full_export)
  human_yeast_variant_maps <- load_human_yeast_variant_maps(full_table = full_export)
  provean                  <- load_provean(full_table = full_export)
  phylop                   <- load_phylop()
  phastcons                <- load_phastcons()
  costanzo                 <- load_costanzo()
  codonfm                  <- load_codonfm()
  sgd_orf_status           <- load_sgd_orf_status()
  foldx                    <- load_foldx(full_table = full_export)
  evo2                     <- load_evo2()
  rsa                      <- load_rsa()
  gene_pnps                <- compute_gene_pnps()
  gene_expr                <- load_gal_gene_expr()
  biogrid                  <- load_biogrid()
  esm_gene_stat            <- load_esm_gene_stat(preset = "proteome_scan")  # proteome-wide masked-marginal aggregate
  esm1b_gene_stat          <- tryCatch(load_esm1b_gene_stat(),
                                       error = function(e) { message("esm1b_gene_stat skipped: ", conditionMessage(e)); NULL })
  bystander_consequences   <- load_bystander_consequences()
  codon_scores             <- load_synonymous_codon_scores(full_table = full_export)
  cds_lengths              <- load_cds_lengths()
  efficiency_flags         <- load_guide_efficiency_flags(required = FALSE)
  forecast_be              <- load_forecast_be()
  ospred                   <- load_ospred_scores()
  crispr_tool_scores       <- load_crispr_tool_scores(required = FALSE)
  # gRNA RNAfold MFE showed only negligible incremental dropout signal, so skip
  # guide-level RNAfold annotations in the production export.
  rnafold_guide            <- NULL
  yeast_alignment_features <- load_yeast_alignment_features(df = full_export$df)
  rnafold_mrna             <- load_rnafold_mrna()
  # Per-gene gene-extent overlap with Verified ORFs (strand-agnostic).
  # Drives verified_overlap_genes / any_overlap_is_essential downstream,
  # which separates true Dubious/Uncharacterized-essential hits from the
  # deletion-collection-artifact background.
  gene_overlap             <- compute_gene_overlap_meta(
    rtracklayer::import.gff3(
      "data/yeast_ref/S288C_reference_genome_R64-5-1_20240529/saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz"
    )
  )

  full_export <- join_full_cbe_annotations(
    full_export              = full_export,
    cache_path               = cache_path,
    blosum_long              = blosum_long,
    esm_screen               = esm_screen,
    esm1b_screen             = esm1b_screen,
    mutfunc                  = mutfunc,
    interpro                 = interpro,
    allele_frequencies       = allele_frequencies,
    yeast_var_annot          = yeast_var_annot,
    human_yeast_variant_maps = human_yeast_variant_maps,
    provean                  = provean,
    foldx                    = foldx,
    evo2                     = evo2,
    rsa                      = rsa,
    yeast_alignment_features = yeast_alignment_features,
    rnafold_mrna             = rnafold_mrna,
    phylop                   = phylop,
    phastcons                = phastcons,
    costanzo                 = costanzo,
    codonfm                  = codonfm,
    sgd_orf_status           = sgd_orf_status,
    gene_pnps                = gene_pnps,
    gene_expr                = gene_expr,
    biogrid                  = biogrid,
    esm_gene_stat            = esm_gene_stat,
    esm1b_gene_stat          = esm1b_gene_stat,
    bystander_consequences   = bystander_consequences,
    codon_scores             = codon_scores,
    cds_lengths              = cds_lengths,
    efficiency_flags         = efficiency_flags,
    forecast_be              = forecast_be,
    ospred                   = ospred,
    crispr_tool_scores       = crispr_tool_scores,
    rnafold_guide            = rnafold_guide,
    gene_overlap             = gene_overlap
    )

  if (!is.null(rguides) && length(rguides) > 0L) {
    rg_df <- data.frame(
      guide       = as.character(rguides),
      is_rguide   = TRUE,
      CONSEQUENCE = "rguide",
      stringsAsFactors = FALSE
    )
    rg_df <- rg_df[!rg_df$guide %in% full_export$df$guide, , drop = FALSE]
    if (nrow(rg_df) > 0L) {
      full_export$df <- stack_fill(full_export$df, rg_df, factor_mode = "union")
      full_export$df$is_rguide[is.na(full_export$df$is_rguide)] <- FALSE
      message(sprintf("Appended %d rguide rows to full export.", nrow(rg_df)))
    }
  }
  full_export$df$is_control <- full_export$df$is_rguide %in% TRUE |
                                full_export$df$CONSEQUENCE %in% "randomer"

  full_export$df$C_count_4_11 <- count_cs_in_expand_editing_window(
    full_export$df$guide, start_pos = 4, end_pos = 11
  )
  # Canonical CBE editing window (4-8) and the wider window (1-12) used to
  # capture bystander potential. bystander_excess = Cs that lie outside the
  # high-efficiency window. All three baked into the cache so downstream
  # scripts (cbe_df, score_set, modeling) all see them.
  full_export$df$c_count_4_8  <- count_cs_in_expand_editing_window(
    full_export$df$guide, start_pos = 4, end_pos = 8
  )
  full_export$df$c_count_1_12 <- count_cs_in_expand_editing_window(
    full_export$df$guide, start_pos = 1, end_pos = 12
  )
  full_export$df$bystander_excess <- full_export$df$c_count_1_12 -
                                     full_export$df$c_count_4_8

  # Per-position bystander hotspots (empirical partial-edit signal):
  #   tier 1 = pos 10 (peak) + pos 16 (real second site) — must filter
  #   tier 2 = tier 1 + pos 3, 9, 11, 12 (5'/3' shoulders) — filter if affordable
  for (p in c(3L, 9L, 10L, 11L, 12L, 16L)) {
    full_export$df[[paste0("c_at_", p)]] <-
      as.integer(substr(full_export$df$guide, p, p) == "C")
  }
  full_export$df$bystander_tier1_pass <- full_export$df$c_at_10 == 0 &
                                          full_export$df$c_at_16 == 0
  full_export$df$bystander_tier2_pass <- full_export$df$c_at_3 == 0 &
                                          full_export$df$c_at_9 == 0 &
                                          full_export$df$c_at_10 == 0 &
                                          full_export$df$c_at_11 == 0 &
                                          full_export$df$c_at_12 == 0 &
                                          full_export$df$c_at_16 == 0

  # YeTFaSCo PWM Δ features — joined from precomputed cache built by
  # tools/pwm_delta/01_build_pwm_delta.R. Keyed on mnv_id = chrom:pos:REF:ALT.
  pwm_cache <- yeastannot::ya_cache("pwm_delta_mnv.qs")
  if (file.exists(pwm_cache)) {
    message("Joining PWM Δ features from ", pwm_cache)
    pwm <- qs2::qs_read(pwm_cache)
    .to_char <- function(x) if (is.list(x)) vapply(x, function(v) v[[1]], character(1)) else as.character(x)
    chrom_vec <- vapply(full_export$df$vcf_id,
                        function(v) sub("^([^:]+):.*", "\\1", v[[1]]),
                        character(1))
    full_export$df$mnv_id <- paste(chrom_vec,
                                   as.integer(full_export$df$pos),
                                   .to_char(full_export$df$REF),
                                   .to_char(full_export$df$ALT),
                                   sep = ":")
    ## Summary cols only — per-motif `pwm_delta_<motif>` cols stay in the
    ## sidecar cache (data/cache/pwm_delta_mnv.qs) and can be joined ad-hoc
    ## when a downstream script needs per-TF resolution.
    summary_cols <- grep(
      "^pwm_(delta_(loss|gain)_max|loss_tf|gain_tf|n_hits)",
      names(pwm), value = TRUE
    )
    full_export$df <- dplyr::left_join(
      full_export$df,
      pwm[, c("mnv_id", summary_cols), with = FALSE],
      by = "mnv_id"
    )
    message("  joined ", length(summary_cols), " PWM Δ summary columns ",
            "(per-motif cols available in ", pwm_cache, ")")
  } else {
    message("PWM Δ cache not found at ", pwm_cache,
            " — skipping join (run tools/pwm_delta/01_build_pwm_delta.R)")
  }

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(full_export, cache_path)
  message("Full export cache saved: ", cache_path)

  full_export
    }


    load_full_cbe_export_table <- function(
  guides_path   = file.path("data", "CBE_GUIDES", "CBE_filtered.qs"),
  cache_path    = ye_cache("annotation_base.qs"),
  randomer_rows = NULL,
  targeting_guides = NULL,
  use_cache     = TRUE,
  refresh_cache = FALSE
) {
  if (use_cache && !refresh_cache && file.exists(cache_path)) {
    return(as_full_export_container(qs2::qs_read(cache_path)))
  }

  export_tbl <- load_full_guide_table(
    guides_path = guides_path,
    randomer_rows = randomer_rows,
    include_randomers = TRUE,
    targeting_guides = targeting_guides
  )
  export_tbl <- normalize_chr_pos_from_gedit(export_tbl)

  variant_rows <- !(export_tbl$CONSEQUENCE %in% c("randomer"))
  variant_rows[is.na(variant_rows)] <- TRUE

  conflict_raw <- NULL
  if (any(variant_rows)) {
    coding_reannotated <- canonicalize_otable_coding_annotations(
      export_tbl[variant_rows, , drop = FALSE]
    )
    conflict_raw <- attr(coding_reannotated, "conflict_raw", exact = TRUE)
    export_tbl <- harmonize_aat_coding_annotations(export_tbl, coding_reannotated)
  }

  export_tbl <- canonicalize_aat_annotation_schema(export_tbl)

  # Build vcf_id, gene_aa_id, gene_aa_id_no_allele — required by all join functions
  if (!all(c("vcf_id", "gene_aa_id", "gene_aa_id_no_allele") %in% names(export_tbl))) {
    export_tbl <- obtain_variant_ids_for_matching(export_tbl)$df
  }

  if (!"ALIAS" %in% names(export_tbl)) {
    export_tbl$ALIAS <- export_tbl$GENEID
  }

  if (all(c("POSAA.delta", "REFAA.delta", "VARAA.delta") %in% names(export_tbl))) {
    export_tbl <- export_tbl %>%
      dplyr::mutate(
        n_aa_changes = lengths(POSAA.delta),
        aa_pos = flatten_listcol_chr(POSAA.delta),
        aa_ref = flatten_listcol_chr(REFAA.delta),
        aa_alt = flatten_listcol_chr(VARAA.delta),
        aa_change = flatten_aa_change(POSAA.delta, REFAA.delta, VARAA.delta),
        aa_multi_edit = n_aa_changes > 1
      )
  }

  if (all(c("noncoding_class", "nearest_tss_signed_dist") %in% names(export_tbl))) {
    export_tbl <- export_tbl %>%
      dplyr::mutate(
        ## One promoter class, 0-250 bp. A 0-100 / 100-250 split is not part of the
        ## manuscript's vocabulary: every rate, test and figure pooled the two back
        ## together, in five separate places. Emitting the pooled class here removes
        ## that re-pooling rather than hiding it, and nothing is lost --
        ## nearest_tss_signed_dist is carried continuously beside this column, so any
        ## finer cut can still be derived.
        noncoding_subset = dplyr::case_when(
          noncoding_class == "upstream" &
            !is.na(nearest_tss_signed_dist) &
            abs(nearest_tss_signed_dist) <= 250  ~ "promoter_0_250",
          noncoding_class == "upstream"           ~ "upstream_distal",
          TRUE                                    ~ noncoding_class
        )
      )
  }

  full_export <- list(
    df = export_tbl,
    variant_lookups = build_full_variant_lookups(export_tbl),
    conflict_raw = conflict_raw
  )
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(full_export, cache_path)
  full_export
}

join_full_cbe_annotations <- function(
  full_export,
  cache_path               = ye_cache("cbe_full_export.qs"),
  blosum_long              = NULL,
  esm_screen               = NULL,
  esm1b_screen             = NULL,
  mutfunc                  = NULL,
  interpro                 = NULL,
  allele_frequencies       = NULL,
  yeast_var_annot          = NULL,
  human_yeast_variant_maps = NULL,
  provean                  = NULL,
  yeast_alignment_features = NULL,
  foldx                    = NULL,
  evo2                     = NULL,
  rsa                      = NULL,
  rnafold_mrna                  = NULL,
  phylop                   = NULL,
  phastcons                = NULL,
  costanzo                 = NULL,
  codonfm                  = NULL,
  sgd_orf_status           = NULL,
  gene_pnps                = NULL,
  gene_expr                = NULL,
  biogrid                  = NULL,
  esm_gene_stat            = NULL,
  esm1b_gene_stat          = NULL,
  bystander_consequences   = NULL,
  codon_scores             = NULL,
  cds_lengths              = NULL,
  efficiency_flags         = NULL,
  forecast_be              = NULL,
  ospred                   = NULL,
  crispr_tool_scores        = NULL,
  rnafold_guide                 = NULL,
  gene_overlap                  = NULL,
  save_sidecars                 = TRUE
) {
  full_table <- full_export$df
  conflict_raw <- full_export$conflict_raw
  variant_lookups <- full_export$variant_lookups

  full_annot <- apply_context_annotation_joins_to_full(
    full_export              = full_export,
    blosum_long              = blosum_long,
    esm_screen               = esm_screen,
    esm1b_screen             = esm1b_screen,
    mutfunc                  = mutfunc,
    interpro                 = interpro,
    allele_frequencies       = allele_frequencies,
    yeast_var_annot          = yeast_var_annot,
    human_yeast_variant_maps = human_yeast_variant_maps,
    provean                  = provean,
    yeast_alignment_features = yeast_alignment_features,
    foldx                    = foldx,
    evo2                     = evo2,
    rsa                      = rsa
  )

  full_annot <- join_prediction_annotations(
    cbe_data_annot_id = full_annot,
    esm               = NULL,
    codonfm           = NULL,
    rnafold_mrna            = rnafold_mrna
  )

  full_annot <- join_synonymous_codon_scores(
    cbe_data_annot_id = full_annot,
    codon_scores      = codon_scores
  )

  full_annot <- apply_shared_annotation_joins(
    cbe_data_annot_id    = full_annot,
    phylop               = phylop,
    phastcons            = phastcons,
    costanzo             = costanzo,
    codonfm              = codonfm,
    gene_pnps            = gene_pnps,
    sgd_orf_status       = sgd_orf_status,
    gene_expr            = gene_expr,
    cds_lengths          = cds_lengths,
    biogrid              = biogrid,
    esm_gene_stat        = esm_gene_stat,
    esm1b_gene_stat      = esm1b_gene_stat,
    bystander_consequences = bystander_consequences,
    gene_overlap         = gene_overlap
  )


  full_annot <- join_guide_level_annotations(
    cbe_data_annot_id = full_annot,
    efficiency_flags  = efficiency_flags,
    forecast_be       = forecast_be,
    ospred            = ospred,
    crispr_tool_scores = crispr_tool_scores,
    rnafold_guide          = rnafold_guide
  )

  full_table <- full_annot$df

  long_tables <- attach_long_tables_to_full(full_table, primary = full_annot)

  if (isTRUE(save_sidecars)) {
    save_long_tables(full_annot)
    save_annotation_screens(c(full_annot$screens, list(cbe_data_annot_id = full_annot)))
  }

  full_export$df <- full_table
  full_export$variant_lookups <- variant_lookups
  full_export$conflict_raw <- conflict_raw
  full_export$long_tables <- long_tables
  full_export
}

apply_context_annotation_joins_to_full <- function(
  full_export,
  blosum_long = NULL,
  esm_screen = NULL,
  esm1b_screen = NULL,
  mutfunc = NULL,
  interpro = NULL,
  allele_frequencies = NULL,
  yeast_var_annot = NULL,
  human_yeast_variant_maps = NULL,
  provean = NULL,
  yeast_alignment_features = NULL,
  foldx = NULL,
  evo2 = NULL,
  rsa = NULL
) {
  annot <- full_export
  annot$df <- annot$df %>%
    dplyr::mutate(model_gene_id = dplyr::coalesce(GENEID, nearest_GENEID))

  screens <- list()

  if (!is.null(mutfunc)) {
    annot <- join_mutfunc(annot, mutfunc)
    screens$mutfunc_screen <- mutfunc
  }
  if (!is.null(interpro)) {
    annot <- join_interpro(annot, interpro)
  }
  if (!is.null(esm_screen)) {
    annot <- join_esm(annot, esm_screen)
    screens$esm_screen <- esm_screen
  }
  if (!is.null(esm1b_screen)) {
    annot <- join_esm1b(annot, esm1b_screen)
    screens$esm1b_screen <- esm1b_screen
  }
  if (!is.null(human_yeast_variant_maps)) {
    annot <- join_human_yeast_variant_maps(annot, human_yeast_variant_maps)
    screens$human_yeast_variant_maps_screen <- human_yeast_variant_maps
  }
  if (!is.null(allele_frequencies)) {
    annot <- join_yeast_population(
      annot,
      allele_frequencies,
      yeast_var_annot = yeast_var_annot
    )
    screens$af_screen         <- allele_frequencies
    screens$yeast_var_annot   <- yeast_var_annot
  }
  if (!is.null(provean)) {
    annot <- join_provean(annot, provean)
    screens$provean_screen <- provean
  }
  if (!is.null(blosum_long)) {
    annot <- join_blosum(annot, blosum_long)
  }
  if (!is.null(yeast_alignment_features)) {
    aln_features <- if (is.data.frame(yeast_alignment_features)) {
      yeast_alignment_features
    } else {
      yeast_alignment_features$features
    }
    if (!is.null(aln_features)) {
      annot$df <- dplyr::left_join(annot$df, aln_features, by = "gUID")
    }
    if (is.list(yeast_alignment_features) && !is.data.frame(yeast_alignment_features)) {
      annot$yeast_aln_long <- yeast_alignment_features$long
    }
  }
  if (!is.null(foldx)) {
    annot <- join_foldx(annot, foldx)
  }
  if (!is.null(evo2)) {
    annot <- join_evo2(annot, evo2)
  }
  if (!is.null(rsa)) {
    annot <- join_rsa(annot, rsa)
  }

  annot$screens <- screens
  annot
}

#' Join prediction annotations into a CBE variant data container.
#'
#' @param cbe_data_annot_id CBE variant data container (list with $df)
#' @param evo2              data.table with gUID and evo2 columns
#' @param esm               data.table with variant_id and score columns
#' @param codonfm           data.table with gUID and codonfm columns
#' @param rnafold_mrna           data.table with gUID and rnafold_mrna columns
#' @return Updated cbe_data_annot_id
join_prediction_annotations <- function(cbe_data_annot_id,
                                          evo2 = NULL,
                                          esm = NULL,
                                          codonfm = NULL,
                                          rnafold_mrna = NULL) {
  df <- cbe_data_annot_id$df
  stopifnot("gUID" %in% names(df))

  join_one <- function(df, annot, key = "gUID") {
    if (is.null(annot) || !key %in% names(annot)) {
      return(df)
    }
    annot <- tibble::as_tibble(annot)
    join_cols <- setdiff(names(annot), key)
    if (length(join_cols) == 0L) {
      return(df)
    }
    df %>%
      dplyr::select(-dplyr::any_of(join_cols)) %>%
      dplyr::left_join(
        annot %>% dplyr::distinct(.data[[key]], .keep_all = TRUE),
        by = key
      )
  }

  if (!is.null(esm) && all(c("variant_id", "total_llr", "mean_llr",
                              "missense_llr", "stop_llr") %in% names(esm))) {
    # esm_score_min: most-deleterious single-residue substitution. Derived
    # from per_position because the cache ships missense_llr as a sum, not a
    # min. Falls back to missense_llr when per_position is empty (single-AA
    # variants — sum equals min trivially).
    if ("per_position" %in% names(esm)) {
      esm_min_per_row <- vapply(esm$per_position, function(p) {
        if (is.null(p) || !nrow(p)) NA_real_ else min(p$llr, na.rm = TRUE)
      }, numeric(1))
    } else {
      esm_min_per_row <- esm$missense_llr
    }
    esm <- tibble::as_tibble(esm) %>%
      dplyr::mutate(esm_score_min_calc = esm_min_per_row) %>%
      dplyr::transmute(
        gUID = as.character(variant_id),
        esm_total_llr = total_llr,
        esm_mean_llr = mean_llr,
        esm_score_min = ifelse(is.na(esm_score_min_calc),
                               missense_llr, esm_score_min_calc),
        esm_stop_proxy = stop_llr,
        esm_n_mutations = n_mutations
      )
  } else {
    esm = NULL
  }

  df <- join_one(df, evo2)
  df <- join_one(df, esm)
  df <- join_one(df, codonfm)
  df <- join_one(df, rnafold_mrna)

  cbe_data_annot_id$df <- df
  cbe_data_annot_id
}

#' Join guide-level annotations (keyed by guide sequence) into a container.
#'
#' @param cbe_data_annot_id CBE variant data container (list with $df)
#' @param efficiency_flags  data.frame with guide quality flags
#' @param forecast_be       data.frame with forecast_be_score
#' @param ospred            data.frame with OSpred score
#' @param crispr_tool_scores data.frame with guide-level CRISPR tool scores
#' @param rnafold_guide          data.frame with rnafold_guide features
#' @return Updated cbe_data_annot_id
join_guide_level_annotations <- function(cbe_data_annot_id,
                                         efficiency_flags = NULL,
                                         forecast_be = NULL,
                                         ospred = NULL,
                                         crispr_tool_scores = NULL,
                                         rnafold_guide = NULL) {
  df <- cbe_data_annot_id$df
  stopifnot("guide" %in% names(df))

  if (!is.null(efficiency_flags)) {
    efficiency_cols <- c("guide_efficiency_score", "guide_predicted_efficient", "good_guide", "guide_is_efficient")
    df <- df %>%
      dplyr::select(-dplyr::any_of(efficiency_cols)) %>%
      dplyr::left_join(
        efficiency_flags %>% dplyr::select(guide, dplyr::any_of(efficiency_cols)),
        by = "guide"
      )
  }

  if (!is.null(forecast_be)) {
    df <- df %>%
      dplyr::select(-dplyr::any_of("forecast_be_score")) %>%
      dplyr::left_join(forecast_be %>% dplyr::select(guide, dplyr::any_of("forecast_be_score")),
                       by = "guide")
  }

  if (!is.null(ospred)) {
    df <- df %>%
      dplyr::select(-dplyr::any_of("OSpred")) %>%
      dplyr::left_join(ospred %>% dplyr::select(guide, dplyr::any_of("OSpred")),
                       by = "guide")
  }

  if (!is.null(crispr_tool_scores)) {
    crispr_cols <- c("score_rs1", "score_rs3", "score_rater")
    df <- df %>%
      dplyr::select(-dplyr::any_of(crispr_cols)) %>%
      dplyr::left_join(
        crispr_tool_scores %>% dplyr::select(guide, dplyr::any_of(crispr_cols)),
        by = "guide"
      )
  }

  if (!is.null(rnafold_guide)) {
    rnafold_guide_cols <- setdiff(names(rnafold_guide), "guide")
    df <- df %>%
      dplyr::select(-dplyr::any_of(rnafold_guide_cols)) %>%
      dplyr::left_join(rnafold_guide, by = "guide")
  }

  cbe_data_annot_id$df <- df
  cbe_data_annot_id
}

join_identifier_prediction_annotations_to_full <- function(full_table,
                                                           foldx = NULL,
                                                           rsa = NULL) {
  stopifnot("gUID" %in% names(full_table))

  out <- full_table

  if (!is.null(foldx) && "gene_aa_id" %in% names(out)) {
    foldx_dt <- data.table::as.data.table(foldx)
    df <- data.table::as.data.table(out)
    stop_rows <- df$CONSEQUENCE %in% "stop_gained"

    gaaid_flat <- data.table::data.table(
      gUID = rep(df$gUID, lengths(df$gene_aa_id)),
      gene_aa_id = unlist(df$gene_aa_id)
    )
    gaaid_flat <- gaaid_flat[!is.na(gene_aa_id)]

    foldx_long <- merge(gaaid_flat, foldx_dt, by = "gene_aa_id", all.x = FALSE)
    foldx_sum <- foldx_long[order(-foldx_ddg), .(
      foldx_ddg = foldx_ddg[1],
      foldx_ddg_destab = foldx_ddg[1] >= 2,
      foldx_n_replicates = foldx_n_replicates[1]
    ), by = gUID]

    out <- out %>%
      dplyr::select(-dplyr::any_of(c("foldx_ddg", "foldx_ddg_destab", "foldx_n_replicates"))) %>%
      dplyr::left_join(tibble::as_tibble(foldx_sum), by = "gUID")
    out$foldx_ddg[stop_rows] <- NA_real_
    out$foldx_ddg_destab[stop_rows] <- NA
    out$foldx_n_replicates[stop_rows] <- NA_integer_
  }

  if (!is.null(rsa) && "gene_aa_id" %in% names(out)) {
    rsa_dt <- data.table::as.data.table(rsa)
    df <- data.table::as.data.table(out)

    gaaid_flat <- data.table::data.table(
      gUID = rep(df$gUID, lengths(df$gene_aa_id)),
      gene_aa_id = unlist(df$gene_aa_id)
    )
    gaaid_flat <- gaaid_flat[!is.na(gene_aa_id)]
    parts <- data.table::tstrsplit(gaaid_flat$gene_aa_id, ":", fixed = TRUE)
    gaaid_flat[, orf := parts[[1]]]
    gaaid_flat[, position := as.integer(parts[[2]])]

    rsa_cols <- intersect(c("rsa", "secondary_structure", "plddt", "asa"), names(rsa_dt))
    rsa_long <- merge(
      gaaid_flat,
      rsa_dt[, c("orf", "position", rsa_cols), with = FALSE],
      by = c("orf", "position"),
      all.x = FALSE
    )

    rsa_sum <- rsa_long[order(rsa), {
      res <- list(
        rsa = rsa[1],
        secondary_structure = secondary_structure[1]
      )
      if ("plddt" %in% names(rsa_long)) res$af2_plddt <- plddt[1]
      res
    }, by = gUID]

    out <- out %>%
      dplyr::select(-dplyr::any_of(c("rsa", "secondary_structure", "af2_plddt"))) %>%
      dplyr::left_join(tibble::as_tibble(rsa_sum), by = "gUID")
  }

  out
}

#' Return the names of columns that only exist in the observed screen data.
#' @return Character vector.
full_table_screen_only_cols <- function() {
  c("estimate", "std.error", "statistic", "FDR", "p.value", "padj")
}

#' Return the names of columns related to guide-level performance.
#' @return Character vector.
full_table_guide_level_cols <- function() {
  c(
    "lr_nonfunctional_prob", "predicted_efficiency", "good_guide", "guide_efficiency",
    "forecast_be_score", "OSpred",
    "score_rs1", "score_rs3", "score_rater",
    "spacer_mfe", "guide_pam_mfe", "guide_gc", "guide_pam_gc"
  )
}

#' Return the names of columns that define the identity of a guide.
#' @return Character vector.
full_table_identity_cols <- function() {
  c("gUID", "guide", "g30", "is_rguide")
}

#' Derive analysis-ready tables (cbe_df, rguide_df) from the master export.
#'
#' Filters the master reference to quality-passing guides and joins experimental
#' fitness data from screen_stats.
#'
#' @param full_export  The master annotated container (output of load_cbe_full_export).
#' @param screen_stats Experimental results (output of load_screen_stats).
#' @return List with $cbe_df, $rguide_df, and $conflict_df.
derive_cbe_tables_from_full <- function(full_export,
                                        screen_stats) {
  # 1. Merge experimental data into a working subset
  df <- merge_experimental_data_into_full(
    full_table  = full_export,
    observed_df = screen_stats
  )

  # 2. Derive rguide_df (non-targeting reference controls) — require an
  #    estimate. No guide_is_efficient filter: rguides don't edit, so the
  #    depletion-signal flag would just bias the null distribution.
  rguide_df <- df[df$is_rguide %in% TRUE & !is.na(df$estimate), ]

  # 3. Derive randomer_guide_df (genome-targeting random sequences). These
  #    DO edit the genome and have the same depletion-signal structure as
  #    real variant guides, so we apply the same guide_is_efficient filter
  #    as cbe_df for an apples-to-apples comparison.
  randomer_guide_df <- df[!df$is_rguide %in% TRUE & grepl("rndmer", df$gUID) &
                          !is.na(df$estimate) &
                          df$guide_is_efficient %in% TRUE, ]

  # 4. Derive cbe_df (quality-filtered screen data)
  cbe_df <- data.table::as.data.table(df)[!is_rguide %in% TRUE & !grepl("rndmer", gUID) & !is.na(estimate)]

  # Check if quality flags joined during load_cbe_full_export exist
  if (!"guide_is_efficient" %in% names(cbe_df)) {
     warning("Guide efficiency flags missing in master table; falling back to empirical data.")
     cbe_df[, guide_is_efficient := good_guide]
  }

  # Final cleanup for missing flags (e.g. guides not in the ML export)
  cbe_df[is.na(guide_is_efficient), guide_is_efficient := good_guide]

  # Apply final quality filter
  cbe_df <- cbe_df[guide_is_efficient %in% TRUE]

  # 4. Ensure AA change summary columns are present
  if (!all(c("n_aa_changes", "aa_pos", "aa_ref", "aa_alt", "aa_change") %in% names(cbe_df))) {
    cbe_df <- cbe_df %>%
      dplyr::mutate(
        n_aa_changes = lengths(POSAA.delta),
        aa_pos = flatten_listcol_chr(POSAA.delta),
        aa_ref = flatten_listcol_chr(REFAA.delta),
        aa_alt = flatten_listcol_chr(VARAA.delta),
        aa_change = flatten_aa_change(POSAA.delta, REFAA.delta, VARAA.delta)
      )
  }

  cbe_df <- cbe_df %>%
    dplyr::mutate(aa_multi_edit = n_aa_changes > 1)

  # Annotate distance-to-CDS-start (signed, gene-orientation aware).
  # Complements nearest_tss_signed_dist; more meaningful for 5'UTR variants
  # whose host genes can have very long (multi-kb) UTRs from TIF-seq.
  cbe_df <- tryCatch(
    add_distance_to_cds_start(as.data.frame(cbe_df), cds_bounds = load_cds_bounds()),
    error = function(e) {
      warning("Could not annotate dist_to_cds_start: ", conditionMessage(e))
      cbe_df
    }
  )
  cbe_df <- data.table::as.data.table(cbe_df)

  conflict_df <- cbe_df %>% dplyr::filter(conflict_status %in% "conflict")
  message(sprintf("Derived cbe_df: %d rows (%d rguides, %d randomers, %d conflicts)",
                  nrow(cbe_df), nrow(rguide_df), nrow(randomer_guide_df), nrow(conflict_df)))

  ## Mundlak within-between adjustment (attach_joint_adjusted) was
  ## retired 2026-06-04 because the within-class slope correction
  ## created per-variant artifacts: 9.7% sign flips overall, 58% of
  ## essential PTC variants in the sensitive-or-high tier
  ## (|estimate_adj - estimate| / SE > 1), and a +7.5pp essential-PTC
  ## FDR rate boost that was largely artifact (joint logistic with
  ## class × essential × covariate interactions on raw outcome
  ## reproduces +0.5pp). cbe_df now ships with raw estimate / p /
  ## FDR / bonferroni only. For cross-class and feature-enrichment
  ## claims that need confounder control, fit the joint glm (class ×
  ## essential × activity + bystander interactions on raw outcome)
  ## in the analysis tree. It is not in this package, and neither are
  ## the archived helpers that went with it.
  cbe_df <- data.table::as.data.table(cbe_df)

  list(cbe_df = cbe_df, rguide_df = rguide_df, randomer_guide_df = randomer_guide_df, conflict_df = conflict_df)
}

#' Join observed experimental statistics into the full reference table.
#'
#' @param full_table  The annotated reference table.
#' @param observed_df The data frame containing screen results.
#' @return The updated reference table.
join_universal_annotations_to_full <- function(full_table, observed_df) {
  stopifnot("gUID" %in% names(full_table), "gUID" %in% names(observed_df))

  excluded <- unique(c(
    full_table_screen_only_cols(),
    full_table_guide_level_cols(),
    full_table_identity_cols()
  ))

  universal_cols <- setdiff(names(observed_df), excluded)
  universal_cols <- intersect(universal_cols, names(observed_df))

  if (!"gUID" %in% universal_cols) {
    universal_cols <- c("gUID", universal_cols)
  }

  join_cols <- setdiff(universal_cols, "gUID")
  if (length(join_cols) == 0L) {
    return(full_table)
  }

  full_table %>%
    dplyr::select(-dplyr::any_of(join_cols)) %>%
    dplyr::left_join(
      observed_df %>%
        dplyr::filter(!is.na(gUID)) %>%
        dplyr::select(dplyr::all_of(universal_cols)) %>%
        dplyr::distinct(gUID, .keep_all = TRUE),
      by = "gUID"
    )
}

#' Merge empirical fitness data and labels into the master reference.
#'
#' @param full_table  The annotated reference table.
#' @param observed_df The data frame containing screen results.
#' @return The merged master table.
merge_experimental_data_into_full <- function(full_table, observed_df) {
  full_table <- get_full_export_df(full_table)
  stopifnot("guide" %in% names(full_table), "guide" %in% names(observed_df))

  experimental_cols <- unique(c("guide", names(observed_df)))

  if (length(experimental_cols) <= 1L) {
    return(full_table)
  }

  merge_cols <- setdiff(experimental_cols, "guide")
  out <- full_table %>%
    dplyr::select(-dplyr::any_of(merge_cols)) %>%
    dplyr::left_join(
      observed_df %>%
        dplyr::filter(!is.na(guide)) %>%
        dplyr::select(dplyr::all_of(experimental_cols)) %>%
        dplyr::distinct(guide, .keep_all = TRUE),
      by = "guide"
    )

  if (!"is_rguide" %in% names(out)) {
    out$is_rguide <- FALSE
  } else {
    out <- out %>%
      dplyr::mutate(is_rguide = dplyr::coalesce(is_rguide, FALSE))
  }

  out
}

attach_long_tables_to_full <- function(full_table, primary, fallback = NULL) {
  long_names <- c(
    "tfbs_long", "psites_long", "sift_long", "exp_long", "mod_long",
    "esm_long", "hvm_long", "interpro_long", "foldx_long", "rsa_long",
    "noncoding_targets_long", "yeast_aln_long"
  )
  long_tables <- primary[intersect(long_names, names(primary))]
  if (!is.null(fallback)) {
    for (nm in setdiff(long_names, names(long_tables))) {
      if (!is.null(fallback[[nm]])) {
        long_tables[[nm]] <- fallback[[nm]]
      }
    }
  }
  long_tables
}

append_randomer_rows <- function(export_tbl, randomer_rows = NULL) {
  if (is.null(randomer_rows)) {
    manifest      <- load_array_manifest()
    randomer_rows <- manifest$randomer_rows
  }

  if (is.null(randomer_rows) || nrow(randomer_rows) == 0L) {
    return(export_tbl)
  }

  ## Tag randomer rows with CONSEQUENCE = "randomer". Mirrors the
  ## noncoding tagging in normalize_full_cbe_guides(). Without this,
  ## randomers end up with CONSEQUENCE = NA in the export, and any
  ## downstream filter that expects `CONSEQUENCE %in% "randomer"`
  ## (the normalize/export paths in this file) silently misses them.
  if (!"CONSEQUENCE" %in% names(randomer_rows)) {
    randomer_rows$CONSEQUENCE <- "randomer"
  } else {
    missing_consequence <- is.na(randomer_rows$CONSEQUENCE) |
                           randomer_rows$CONSEQUENCE == ""
    randomer_rows$CONSEQUENCE[missing_consequence] <- "randomer"
  }

  out <- stack_fill(export_tbl, randomer_rows, factor_mode = "union")

  if ("gUID" %in% names(out)) {
    out <- out %>%
      dplyr::distinct(gUID, .keep_all = TRUE)
  } else {
    out <- out %>%
      dplyr::distinct()
  }

  normalize_chr_pos_from_gedit(out)
}

normalize_full_cbe_guides <- function(x) {
  if (!is.list(x)) {
    stop("Unsupported CBE guide object type: ", paste(class(x), collapse = "/"))
  }

  has_core <- all(c("c.edits", "nc.edits") %in% names(x))
  if (!has_core) {
    stop(
      "Could not find c.edits/nc.edits in full guide object. Available top-level names: ",
      paste(names(x), collapse = ", ")
    )
  }

  coding_rows <- data.frame(x[["c.edits"]][, -1])
  noncoding_rows <- data.frame(x[["nc.edits"]][, -1])

  if (!"CONSEQUENCE" %in% names(noncoding_rows)) {
    noncoding_rows$CONSEQUENCE <- "noncoding"
  } else {
    missing_consequence <- is.na(noncoding_rows$CONSEQUENCE) | noncoding_rows$CONSEQUENCE == ""
    noncoding_rows$CONSEQUENCE[missing_consequence] <- "noncoding"
  }

  out <- stack_fill(
    coding_rows,
    noncoding_rows,
    factor_mode = "union"
  )

  if ("rnd.edits" %in% names(x)) {
    out <- stack_fill(
      out,
      data.frame(x[["rnd.edits"]][, -1]),
      factor_mode = "union"
    )
  }

  normalize_chr_pos_from_gedit(out)
}

normalize_chr_pos_from_gedit <- function(df) {
  if (!"gEdit" %in% names(df)) {
    return(df)
  }

  gedit_parts <- data.table::tstrsplit(df$gEdit, ":", fixed = TRUE)
  gedit_chr <- gedit_parts[[1]]
  gedit_pos <- suppressWarnings(as.numeric(gedit_parts[[2]]))

  if (!"chr" %in% names(df)) {
    df$chr <- gedit_chr
  } else {
    bad_chr <- is.na(df$chr) | df$chr == "" | !grepl("^chr", as.character(df$chr))
    df$chr[bad_chr] <- gedit_chr[bad_chr]
  }

  if (!"pos" %in% names(df)) {
    df$pos <- gedit_pos
  } else {
    bad_pos <- is.na(df$pos) | !is.finite(df$pos)
    df$pos[bad_pos] <- gedit_pos[bad_pos]
  }

  df
}
