## Guides -> variants, for window-chemistry editors.
##
## Why this exists. The mapping "this guide installs this variant" can be read
## straight out of the array design object (`c.edits` / `nc.edits` in
## BE_array_101624.qs, 139 MB) instead of computed. Doing that makes the array an
## input to everything, makes ABE a parallel branch of the same blob, and means
## nothing ever checks that the recorded edits agree with what the chemistry would
## actually produce. Deriving them costs little: the same position walk is already
## in edit_bystander.R, over the complement of the window.
##
## An editor here is a triple: which base it acts on, what it becomes, and the
## protospacer-relative positions where it acts. The positions are an arbitrary
## integer vector, not a range, because real windows are not contiguous (the
## existing bystander tiers are {10,16} and {3,9,11,12}).
##
## This covers base editors only, and that is a real distinction rather than an
## omission. For CBE and ABE the variant is an output: you supply a guide and get
## however many editable bases happen to fall in the window, which is why one guide
## can yield zero, one, or a multi-base haplotype, and why 36% of the shipped
## callset is multi-base. For prime editing and HDR the edit is an input, specified
## by the RT template or the donor, so there is nothing to derive and the
## one-guide-one-variant case needs a different entry point. The inverse question,
## "which guide and donor could install this variant", is not answered here: the
## coupled-CRISPR matcher that did it is no longer part of this package.
##
## Output is the variant contract yeastannot annotates: chr, pos, REF, ALT, gUID.

#' Describe a window-chemistry base editor.
#'
#' @param ref       base the deaminase acts on, read on the guide strand.
#' @param alt       what it becomes.
#' @param positions protospacer-relative positions where it acts. Any integer
#'   vector; 1..20 sit on the protospacer, outside that is flanking sequence and
#'   is queried from the genome.
#' @param name      label carried into the output.
#' @export
editor_spec <- function(ref, alt, positions, name = NA_character_) {
  stopifnot(nchar(ref) == 1L, nchar(alt) == 1L, length(positions) >= 1L)
  structure(list(ref = toupper(ref), alt = toupper(alt),
                 positions = as.integer(positions),
                 name = if (is.na(name)) paste0(ref, "to", alt) else name),
            class = "editor_spec")
}

#' The editors these screens actually used.
#'
#' BE3 is the rAPOBEC1 cytosine editor; ABE8e is the evolved TadA-8e adenine
#' editor. Named for the constructs rather than the chemistry class, because
#' "CBE" and "ABE" describe families whose windows differ between members, and
#' the window is the argument that matters here.
#'
#' The default window is BE3's. 4-8 is the canonical rAPOBEC1 window and is what
#' every tier set and filter in this package was built against. ABE8e is widely
#' reported to edit over a broader and differently centred window than BE3, and
#' that has not been confirmed against these screens, so abe8e() inherits 4-8 as
#' a placeholder rather than as a measurement. Set `positions` explicitly before
#' trusting an ABE8e derivation.
#'
#' @rdname editor_spec
#' @export
be3 <- function(positions = 4:8) editor_spec("C", "T", positions, "BE3")

#' @rdname editor_spec
#' @export
abe8e <- function(positions = 4:8) editor_spec("A", "G", positions, "ABE8e")

#' Derive the variants a set of guides installs.
#'
#' @param guides   data frame with a `gUID` column, structured
#'   `chr_gpos_protospacer_strand` as elsewhere in this package.
#' @param editor   an [editor_spec()], e.g. `be3()` or `abe8e()`.
#' @param genome   BSgenome, defaults to sacCer3.
#' @param collapse `TRUE` (default) merges all edits a guide makes into one
#'   multi-base haplotype spanning first to last edited base, which is what
#'   `gEdit` encodes and what the callset carries. `FALSE` returns one row per
#'   edited base.
#' @return data.table with gUID, chr, pos, REF, ALT, n_edits, edited_positions.
#'   REF and ALT are **plus-strand** and equal length. Guides with no editable
#'   base in the window are absent, not NA.
#' @export
guides_to_variants <- function(guides,
                               editor,
                               genome = BSgenome.Scerevisiae.UCSC.sacCer3::BSgenome.Scerevisiae.UCSC.sacCer3,
                               collapse = TRUE) {
  stopifnot(inherits(editor, "editor_spec"), "gUID" %in% names(guides))
  gu <- unique(as.character(guides$gUID))

  ## Targeting guides only, and this guard is not paranoia. The design carries
  ## three gUID shapes:
  ##   chr_pos_seq_strand   482,717  targeting
  ##   NA                       993  rguides, non-targeting controls
  ##   rndmer_1016_SEQ_-         75  randomers
  ## rguides cannot reach here by accident because their gUID is NA, which is why
  ## they are never annotated. Randomers can: `rndmer_1016_AATC..._-` splits on
  ## "_" into exactly four parts like a real gUID, so tstrsplit would return
  ## chr = "rndmer", gpos = 1016 and this function would emit a variant on a
  ## chromosome that does not exist. Fail instead.
  ok <- !is.na(gu) & grepl("^chr[A-Za-z0-9]+_[0-9]+_[ACGTacgt]+_[+-]$", gu)
  if (!all(ok)) {
    bad <- gu[!ok]
    stop(sprintf(paste0("guides_to_variants() takes targeting guides only; %d of %d ",
                        "gUIDs are not chr_pos_seq_strand (e.g. %s). rguides have a ",
                        "NA gUID and randomers are prefixed rndmer_; neither installs ",
                        "a variant, so filter them out before calling."),
                 sum(!ok), length(gu),
                 paste(utils::head(ifelse(is.na(bad), "NA", bad), 2), collapse = ", ")),
         call. = FALSE)
  }

  parts     <- data.table::tstrsplit(gu, "_", fixed = TRUE)
  chr       <- parts[[1]]
  gpos      <- as.integer(parts[[2]])
  guide_seq <- parts[[3]]
  gstrand   <- parts[[4]]
  plus_idx  <- gstrand == "+"
  minus_idx <- gstrand == "-"

  cmp <- function(b) chartr("ACGT", "TGCA", b)
  ## The spec is written on the guide strand; the genome is plus-strand. A minus
  ## guide acting on C is seen as G->A on the plus strand, which is exactly what
  ## edit_bystander.R hardcodes as ifelse(plus_idx, "C", "G").
  ref_plus <- ifelse(plus_idx, editor$ref, cmp(editor$ref))
  alt_plus <- ifelse(plus_idx, editor$alt, cmp(editor$alt))

  rows <- vector("list", length(editor$positions))
  for (i in seq_along(editor$positions)) {
    p <- editor$positions[i]
    ## coordinate mapping, identical to simulate_bystander_consequences():
    ##   + guide: gpos is the first PAM base, plus coord = gpos - 21 + p
    ##   - guide: gpos is the first PAM base read on the minus strand,
    ##            plus coord = gpos + 23 - p
    coord <- integer(length(gu))
    coord[plus_idx]  <- gpos[plus_idx]  - 21L + p
    coord[minus_idx] <- gpos[minus_idx] + 23L - p

    if (p >= 1L && p <= 20L) {
      base_guide <- substr(guide_seq, p, p)
    } else {
      gr_p <- GenomicRanges::GRanges(chr, IRanges::IRanges(coord, width = 1L), strand = "+")
      pb <- as.character(BSgenome::getSeq(genome, gr_p))
      base_guide <- pb
      base_guide[minus_idx] <- cmp(pb[minus_idx])
    }
    keep <- base_guide == editor$ref
    if (!any(keep)) next
    rows[[i]] <- data.table::data.table(
      gUID = gu[keep], chr = chr[keep], pos = coord[keep],
      ref = ref_plus[keep], alt = alt_plus[keep], position = p
    )
  }
  ed <- data.table::rbindlist(rows)
  if (nrow(ed) == 0L) return(ed)
  data.table::setorder(ed, gUID, pos)

  if (!collapse) return(ed[, .(gUID, chr, pos, REF = ref, ALT = alt, position)])

  ## Collapse to one haplotype per guide: span first to last edited base, take
  ## the plus-strand reference over that span, and apply each edit. Bases between
  ## two edits that were not themselves edited stay as they are, which is why the
  ## callset carries rows like GTG>ATA rather than two separate SNVs.
  spans <- ed[, .(chr = chr[1], start = min(pos), end = max(pos),
                  n_edits = .N, edited_positions = paste(position, collapse = ",")),
              by = gUID]
  gr <- GenomicRanges::GRanges(spans$chr,
                               IRanges::IRanges(spans$start, spans$end), strand = "+")
  refseq <- as.character(BSgenome::getSeq(genome, gr))

  altseq <- refseq
  off <- ed$pos - spans$start[match(ed$gUID, spans$gUID)] + 1L
  idx <- match(ed$gUID, spans$gUID)
  for (k in seq_len(nrow(ed))) substr(altseq[idx[k]], off[k], off[k]) <- ed$alt[k]

  out <- data.table::data.table(
    gUID = spans$gUID, chr = spans$chr, pos = spans$start,
    REF = refseq, ALT = altseq,
    n_edits = spans$n_edits, edited_positions = spans$edited_positions,
    editor = editor$name
  )
  ## The genome must agree with the protospacer. Editability is decided from the
  ## protospacer string (substr(guide_seq, p, p)) but REF is read from the genome
  ## at the mapped coordinate. For a correctly recorded guide those are the same
  ## base. When they are not -- a mis-recorded protospacer, the wrong genome build,
  ## an off-by-one in the coordinate mapping -- the function would otherwise emit a
  ## variant whose REF is not the base the editor acts on, and say nothing. A
  ## REF == ALT check does not catch it: a BE3 guide landing on a genomic A yields
  ## A>T, which is wrong but not degenerate.
  obs <- substr(refseq[idx], off, off)
  exp <- ed$ref
  if (any(obs != exp)) {
    i <- which(obs != exp)
    stop(sprintf(paste0("genome disagrees with the protospacer at %d of %d edited ",
                        "positions (e.g. %s position %d: protospacer implies %s, ",
                        "genome has %s). Check the guide records, the genome build, ",
                        "and the gUID coordinate convention."),
                 length(i), length(obs), ed$gUID[i[1]], ed$position[i[1]],
                 exp[i[1]], obs[i[1]]), call. = FALSE)
  }
  out[]
}
