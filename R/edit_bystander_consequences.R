## Per-guide bystander consequence counts: build, cache, load.
##
## This is a yeastedit table. Every input is a CRISPR object -- a protospacer, a
## strand, a position relative to the PAM, an editing window -- and the output is
## keyed by gUID. yeastannot is borrowed only for the reference.
##
## IT BELONGS IN R/, NOT tools/. The directory policy puts in tools/ the things
## that produce a feature column from a non-local model. Nothing here calls one:
## simulate_bystander_consequences() enumerates positions, reads bases out of
## BSgenome, and runs VariantAnnotation::predictCoding(). That is ordinary local
## computation, so it is a package function with a cache like any other derived
## table here. (crispr_tool_scores IS a tools/ job -- it runs crisprScore's
## published models, several of them through Python.)

#' Build the per-guide bystander consequence table.
#'
#' For each targeting guide, simulate a single C->T edit at every editable C
#' outside the canonical 4-8 window, classify each with `predictCoding()`, and
#' tally per (consequence x tier) per gUID. Tiers come from the per-position
#' empirical bystander correlation analysis: `high` = {10, 16},
#' `other` = {3, 9, 11, 12}, `outer` = the rest of the scan.
#'
#' IT DOES NOT READ THE CALLSET. The previous builder took its guide list from
#' `cbe_full_export$df`, which made this look like a post-callset step even though
#' the callset joins the result back in. There was never a real cycle:
#' [simulate_bystander_consequences()] asserts only `"gUID" %in% names(df)` and
#' reads nothing else, so the export was serving purely as a deduplicated list of
#' guides. Taking them from the guide table instead lets this run in the design
#' arm, before any callset exists.
#'
#' @param guides Guide table with a `gUID` column; defaults to the full array.
#' @param reference From `yeastannot::yeast_reference()`; loaded if omitted.
#' @param path Where to cache. `NULL` builds without writing.
#' @param n Optional cap on the number of guides, for a smoke test.
#' @return data frame keyed by gUID, one count column per (consequence x tier).
#' @export
build_bystander_consequences <- function(guides = NULL,
                                         reference = NULL,
                                         path = ye_cache("bystander_consequences.qs"),
                                         n = NULL) {
  if (is.null(guides)) guides <- load_full_guide_table()
  stopifnot("gUID" %in% names(guides))

  ## TARGETING GUIDES ONLY. rguides carry gUID = NA and randomers are prefixed
  ## rndmer_; neither sits at a real coordinate, so neither can have a bystander.
  ## Left in, tstrsplit() would split "rndmer_1016_AATC..._-" into four parts just
  ## like a real gUID and the simulation would emit edits on a chromosome named
  ## "rndmer". Same guard as guides_to_variants().
  gu <- unique(as.character(guides$gUID))
  ok <- !is.na(gu) & grepl("^chr[A-Za-z0-9]+_[0-9]+_[ACGTacgt]+_[+-]$", gu)
  message(sprintf("[bystander] %s unique gUID | %s targeting | %s non-targeting dropped",
                  format(length(gu), big.mark = ","), format(sum(ok), big.mark = ","),
                  format(sum(!ok), big.mark = ",")))
  df <- data.frame(gUID = gu[ok], stringsAsFactors = FALSE)
  if (!is.null(n) && n < nrow(df)) {
    df <- df[seq_len(n), , drop = FALSE]
    message(sprintf("[bystander] capped at %s guides", format(nrow(df), big.mark = ",")))
  }

  if (is.null(reference)) reference <- yeastannot::yeast_reference()
  t0  <- Sys.time()
  agg <- simulate_bystander_consequences(df, reference$txdb, genome = reference$genome)
  message(sprintf("[bystander] %s guides x %d count columns in %.1f min",
                  format(nrow(agg), big.mark = ","), ncol(agg) - 1L,
                  as.numeric(Sys.time() - t0, units = "mins")))

  if (!is.null(path)) {
    ## An empty table would cache and then join as all-NA, which is how the
    ## mutfunc screens were lost on 2026-10-21. Fail instead.
    if (nrow(agg) == 0L)
      stop("refusing to cache an empty bystander table", call. = FALSE)
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    qs2::qs_save(agg, path)
    message("[bystander] wrote ", path)
  }
  agg
}

#' Load the per-guide bystander consequence table.
#'
#' Per-gUID counts of single-C bystander edit consequences, binned by tier
#' (canonical / high / other / outer) x class (missense / syn / stop / noncoding).
#'
#' @param path Path to the cache.
#' @param build Build it with [build_bystander_consequences()] when the cache is
#'   absent, rather than returning `NULL`. `FALSE` by default so a callset build
#'   does not silently start a long job.
#' @return data frame keyed by gUID, or `NULL` if absent and `build = FALSE`.
#' @export
load_bystander_consequences <- function(
  path = ye_cache("bystander_consequences.qs"),
  build = FALSE
) {
  if (!file.exists(path)) {
    if (build) return(build_bystander_consequences(path = path))
    ## A WARNING, NOT A MESSAGE. Returning NULL drops 16 columns from the callset
    ## (bystander_{missense,syn,stop,noncoding}_count_{canonical,high,other,outer})
    ## while the build otherwise succeeds, so at message() level it scrolls past
    ## in a long log and the columns are simply absent with nothing to explain
    ## why. That is exactly how this went unnoticed on 2026-10-21.
    warning("bystander cache missing at ", path,
            "; skipping the join, so the 16 bystander_*_count_* columns will be ",
            "absent. Build it with build_bystander_consequences().",
            call. = FALSE, immediate. = TRUE)
    return(NULL)
  }
  qs2::qs_read(path)
}
