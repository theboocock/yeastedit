#' ABE counterpart of callset_cbe_export_table.R.
#'
#' Builds an annotation-rich, per-guide ABE export table analogous to
#' \code{cbe_full_export}, so ABE callers can use the same shared
#' annotation columns (sgd_orf_status, essential, model_gene_id,
#' verified_overlap_genes, ...) and the same coding + noncoding universe.
#'
#' The post-load joins (canonicalize_otable_coding_annotations,
#' apply_shared_annotation_joins, ...) are already editor-agnostic, so
#' the only ABE-specific piece is the guide-universe loader, which
#' reads \code{ABE$c.edits} + \code{ABE$nc.edits} (+ ABE randomers)
#' from the shared array object.

#' Load ABE coding + noncoding (+ randomer) guide rows from the array.
#'
#' Returns one row per guide in the same shape as \code{load_full_guide_table()}
#' produces for CBE: a data.frame with \code{guide}, \code{CONSEQUENCE},
#' \code{gEdit}, \code{chr}, \code{pos}, ... and an \code{is_targeting_guide}
#' flag.
load_full_abe_guide_table <- function(
  array_path = file.path("data", "arrays", "BE_array_101624.qs"),
  twist_path = "data/twist_order_oct18.tsv",
  include_randomers = TRUE
) {
  array_obj <- qs2::qs_read(array_path, nthreads = 4)
  twist_order <- readr::read_tsv(twist_path, show_col_types = FALSE)
  on_array_guides <- unique(as.character(twist_order$name))

  parts <- list()
  parts$abe_coding <- extract_array_design_rows(
    array_obj,
    branch = c("ABE", "c.edits"),
    editor = "ABE",
    design_group = "targeting",
    variant_type = "coding",
    on_array_guides = on_array_guides
  )
  parts$abe_noncoding <- extract_array_design_rows(
    array_obj,
    branch = c("ABE", "nc.edits"),
    editor = "ABE",
    design_group = "targeting",
    variant_type = "noncoding",
    on_array_guides = on_array_guides,
    default_consequence = "noncoding"
  )
  if (isTRUE(include_randomers)) {
    parts$abe_randomers <- extract_editor_randomer_rows(
      array_obj,
      editor = "ABE",
      on_array_guides = on_array_guides
    )
  }

  ref_df <- stack_design_parts(parts)
  if (is.null(ref_df) || nrow(ref_df) == 0L) {
    stop("No ABE guide-universe rows found in: ", array_path)
  }

  targeting_guides <- ref_df$guide[ref_df$design_group %in% "targeting"]
  ref_df$is_targeting_guide <- ref_df$guide %in% targeting_guides

  ref_df <- normalize_chr_pos_from_gedit(ref_df)
  ref_df <- canonicalize_aat_annotation_schema(ref_df)
  ref_df %>% dplyr::distinct(guide, .keep_all = TRUE)
}

#' Build the ABE annotation base (parallel of \code{load_full_cbe_export_table}).
load_full_abe_export_table <- function(
  array_path    = file.path("data", "arrays", "BE_array_101624.qs"),
  twist_path    = "data/twist_order_oct18.tsv",
  cache_path    = ye_cache("annotation_base_abe.qs"),
  use_cache     = TRUE,
  refresh_cache = FALSE
) {
  if (use_cache && !refresh_cache && file.exists(cache_path) &&
      !is_cache_stale(cache_path, array_path) &&
      !is_cache_stale(cache_path, twist_path)) {
    return(as_full_export_container(qs2::qs_read(cache_path)))
  }

  export_tbl <- load_full_abe_guide_table(
    array_path = array_path,
    twist_path = twist_path,
    include_randomers = TRUE
  )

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
        noncoding_subset = dplyr::case_when(
          noncoding_class == "upstream" &
            !is.na(nearest_tss_signed_dist) &
            abs(nearest_tss_signed_dist) <= 100  ~ "promoter_0_100",
          noncoding_class == "upstream" &
            !is.na(nearest_tss_signed_dist) &
            abs(nearest_tss_signed_dist) <= 250  ~ "promoter_100_250",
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

#' Top-level ABE full export.
#'
#' Mirrors \code{load_cbe_full_export}: assembles the annotation base
#' then applies the same shared annotation join chain via
#' \code{join_full_cbe_annotations()} (editor-agnostic). CBE-specific
#' guide-level scorers (forecast_be, ospred) are passed in too — they
#' simply won't match most ABE guides and stay NA, which is fine.
#'
#' Does not replicate the CBE-specific C-count / bystander_tier passes
#' from \code{load_cbe_full_export} — those are CBE biology.
load_abe_full_export <- function(
  cache_path    = ye_cache("abe_full_export.qs"),
  array_path    = file.path("data", "arrays", "BE_array_101624.qs"),
  twist_path    = "data/twist_order_oct18.tsv",
  force_rebuild = FALSE,
  rerun_internals = FALSE
) {
  base_cache_path <- ye_cache("annotation_base_abe.qs")
  stale <- is_cache_stale(cache_path, base_cache_path)
  if (!force_rebuild && !rerun_internals && !stale && file.exists(cache_path)) {
    message("Loading ABE full export cache: ", cache_path)
    return(as_full_export_container(qs2::qs_read(cache_path)))
  }

  if (force_rebuild) {
    message("Rebuilding ABE full export from base annotations...")
  } else if (rerun_internals) {
    message("Rerunning ABE full export internals from cached base export...")
  } else {
    message("Rebuilding ABE full export table...")
  }

  full_export <- load_full_abe_export_table(
    array_path    = array_path,
    twist_path    = twist_path,
    cache_path    = base_cache_path,
    refresh_cache = force_rebuild
  )

  ## ABE-specific screen caches: the CBE pipeline's *_screen.qs caches are
  ## pre-filtered to CBE's variant universe, so re-using them for ABE silently
  ## drops the ABE-only AA changes. Use a parallel "_abe" set of caches so each
  ## editor gets its own filtered view. Each cache is rebuilt from the raw
  ## source on first ABE run, then reused thereafter.
  ## These are variant annotation screens (esm2, provean, mutfunc, yeast_af,
  ## var_annot), so they belong in yeastannot's cache even though the ABE callset
  ## is what asks for them. Only the "_abe" suffix is yeastedit's contribution.
  abe_cache <- function(name) yeastannot::ya_cache(paste0(name, "_abe.qs"))

  blosum_long              <- load_blosum()
  esm_screen               <- load_esm(
    full_table = full_export, preset = "proteome_scan",
    screen_cache = abe_cache("esm2_proteome_scan_screen")
  )
  interpro                 <- load_interpro()
  allele_frequencies       <- load_yeast_af(
    full_table = full_export, screen_cache = abe_cache("yeast_af_screen")
  )
  ensure_yeast_variant_annotation_caches()
  yeast_var_annot          <- load_yeast_variant_annotations(
    full_table = full_export, screen_cache = abe_cache("yeast_var_annot_screen")
  )
  mutfunc                  <- load_mutfunc(
    full_table = full_export, screen_cache_suffix = "_abe"
  )
  human_yeast_variant_maps <- load_human_yeast_variant_maps(
    screen_cache = abe_cache("human_yeast_variant_maps_screen"),
    full_table = full_export
  )
  provean                  <- load_provean(
    full_table = full_export, screen_cache = abe_cache("provean_screen")
  )
  phylop                   <- load_phylop()
  phastcons                <- load_phastcons()
  costanzo                 <- load_costanzo()
  codonfm                  <- load_codonfm()
  sgd_orf_status           <- load_sgd_orf_status()
  foldx                    <- load_foldx(
    full_table = full_export, screen_cache = abe_cache("foldx_screen_qc")
  )
  evo2                     <- load_evo2()
  rsa                      <- load_rsa()
  gene_pnps                <- compute_gene_pnps()
  gene_expr                <- load_gal_gene_expr()
  biogrid                  <- load_biogrid()
  esm_gene_stat            <- load_esm_gene_stat(preset = "proteome_scan")
  bystander_consequences   <- load_bystander_consequences()
  codon_scores             <- load_synonymous_codon_scores(full_table = full_export)
  cds_lengths              <- load_cds_lengths()
  efficiency_flags         <- load_guide_efficiency_flags(required = FALSE)
  # forecast_be / ospred are CBE-specific scorers; pass NULL for ABE.
  forecast_be              <- NULL
  ospred                   <- NULL
  crispr_tool_scores       <- load_crispr_tool_scores(required = FALSE)
  rnafold_guide            <- NULL
  yeast_alignment_features <- load_yeast_alignment_features(df = full_export$df)
  rnafold_mrna             <- load_rnafold_mrna()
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
    bystander_consequences   = bystander_consequences,
    codon_scores             = codon_scores,
    cds_lengths              = cds_lengths,
    efficiency_flags         = efficiency_flags,
    forecast_be              = forecast_be,
    ospred                   = ospred,
    crispr_tool_scores       = crispr_tool_scores,
    rnafold_guide            = rnafold_guide,
    gene_overlap             = gene_overlap,
    save_sidecars            = FALSE
  )

  full_export$df$is_control <- full_export$df$is_rguide %in% TRUE |
                                full_export$df$CONSEQUENCE %in% "randomer"

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(full_export, cache_path)
  message("ABE full export cache saved: ", cache_path)

  full_export
}
