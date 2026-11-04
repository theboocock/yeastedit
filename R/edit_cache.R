## Where yeastedit keeps its caches.
##
## IT HAS ITS OWN DIRECTORY, AND THAT IS THE POINT. This used to be a one-liner
## deferring to yeastannot::ya_cache_dir(), on the reasoning that "both packages
## agree on one location". That was wrong, and it cost 23 columns.
##
## The two packages hold different kinds of thing. yeastannot caches VARIANT
## annotations: a reference feature intersected with a variant set, like
## provean_screen.qs or mutfunc_sift_screen.qs, which is derived, per-variant-set
## and disposable. yeastedit caches CRISPR artifacts: bystander_consequences.qs,
## crispr_tool_scores.csv, guide_efficiency_flags.csv, keyed by gUID and tied to a
## guide universe rather than a variant set. They have different owners, different
## rebuild triggers and different lifetimes.
##
## Collapsing them onto one path meant yeastedit looked for its own data wherever
## the caller had pointed yeastannot. The pipeline points yeastannot at
## yeastannot/data/cache, so load_bystander_consequences() went looking there,
## found nothing, and returned NULL -- dropping all 16 bystander_*_count_* columns
## from the callset. load_guide_efficiency_flags() and load_crispr_tool_scores()
## did the same for another 7. Every one of those files was present the whole
## time, in yeastedit/data/cache, which is exactly where it belongs.
##
## Resolution order, first hit wins:
##   1. the `dir` argument
##   2. options(yeastedit.cache_dir = )     session, highest precedence
##   3. YEASTEDIT_CACHE_DIR                 environment, for batch and cluster
##   4. tools::R_user_dir("yeastedit", "cache")   the R standard, XDG-aware
##
## It deliberately does NOT fall back to yeastannot's directory. A fallback would
## have hidden this bug rather than fixed it: the lookup would have kept
## succeeding against the wrong tree whenever the two happened to coincide.

#' Directory for yeastedit's caches.
#'
#' @param dir explicit directory; created if absent.
#' @param create make the directory (default TRUE).
#' @return the resolved path.
#' @export
ye_cache_dir <- function(dir = NULL, create = TRUE) {
  p <- dir
  if (is.null(p)) p <- getOption("yeastedit.cache_dir")
  if (is.null(p)) { e <- Sys.getenv("YEASTEDIT_CACHE_DIR", ""); if (nzchar(e)) p <- e }
  if (is.null(p)) p <- tools::R_user_dir("yeastedit", "cache")
  if (create && !dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

#' Path to a named yeastedit cache file.
#' @param name file name, e.g. `"bystander_consequences.qs"`.
#' @param dir  see [ye_cache_dir()].
#' @export
ye_cache <- function(name, dir = NULL) file.path(ye_cache_dir(dir), name)
