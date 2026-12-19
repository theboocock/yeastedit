# yeastedit

Guide → installed variant, and the editing-mechanism covariates that come with it:
how many editable cytosines a guide carries outside its window, and whether its
spacer has a near-cognate site elsewhere in the genome. This is a library, not a
stage. The chain that produces the paper is [`screenprep`](../screenprep) →
[`screenfit`](../screenfit) → `ms_final5`; this package and
[`yeastannot`](../yeastannot) sit alongside it, editing mechanism on one side and
annotation on the other.

Nothing here knows where an annotation comes from. Every input is a CRISPR object —
a protospacer, a strand, a position relative to the PAM, an editing window — and
yeastannot is borrowed only for the reference and for variant-level features. The
boundary runs the other way too: **yeastannot knows nothing about base editors,
yeastedit knows nothing about annotation sources.**

## There are no `man/` pages

21 of the 25 files in `R/` carry roxygen blocks, and those blocks *are* the function
documentation — read them in the source. Roxygen has never been run here, so `?fn`
and `help(package = "yeastedit")` give you nothing.

`NAMESPACE` is a hand-written stub (it says so) naming three exports, while the
source carries 15 `@export` tags. That is deliberate and it matters in practice: the
build loads the package with `devtools::load_all()`, which makes every internal name
reachable, so a script that works in the build will not work against
`R CMD INSTALL`ed yeastedit unless it uses `:::`. Four files carry no roxygen at all:
`design_twist_array.R`, `edit_legacy_helpers.R`, `eff_forecast_be.R`,
`guide_off_target.R`.

## What the manuscript takes

Three functions, reached as `yeastedit::`, and all three are in `NAMESPACE`:

| function | what it gives the fit |
|---|---|
| `attach_tiered_burden_z()` | `burden_high_z`, `burden_other_z`, `burden_outer_z` — out-of-window editable-C counts, tiered by editing sensitivity and standardised |
| `attach_offtarget_flags()` | `ot_strict`, `ot_loose` — genome-wide off-target load, 0/1, deliberately *not* standardised so a coefficient reads directly |
| `fit_gene_level_with_controls()` | a per-gene effect from a weighted `fixest` gene fixed-effect fit that carries the two above as covariates |

The tiers are empirical, from the per-position bystander correlations: `canonical`
is the 4–8 window, `high` is {10, 16}, `other` is {3, 9, 11, 12}, `outer` is
everything else that was scanned. `ot_strict` is a perfect seed+PAM match at a second
site (`guidePAM12PMcount > 1`); `ot_loose` is at least one site within 3 mismatches
next to an NGG/NAG PAM (`n_near_le3 > 0`, from the cached scan below).

`attach_offtarget_flags()` takes the cache path as a required argument with no
default, and errors when the file is absent. That is not fussiness — read the note
above the function before you add a default.

The fourth thing the manuscript uses is not a function call. The design arm,
`base_editor_manifest/build/01_design_arm.R`, loads this package and yeastannot with
`load_all()` and walks `load_array_manifest()` → `build_bystander_consequences()` →
`load_cbe_full_export()` to produce `cbe_full_export.qs`: one row per designed guide,
fully annotated, with no fitness attached. 483,785 rows by 247 columns, about 16
minutes.

## Install

```r
R CMD INSTALL .
```

`DESCRIPTION` has the declared dependencies: `data.table`, `dplyr`, `magrittr`,
`qs2`, `readr` and `yeastannot` in `Imports`, and `Biostrings`, `fixest`,
`GenomicRanges`, `glmnet`, `IRanges`, `S4Vectors` and `xgboost` in `Suggests`. That
is not a complete list of what the code calls with `::`. `BSgenome`,
`BSgenome.Scerevisiae.UCSC.sacCer3`, `VariantAnnotation`, `GenomeInfoDb`,
`rtracklayer`, `tibble`, `tidyr`, `stringr`, `gtools`, `pROC` and `PRROC` all appear
in `R/` and none of them is declared, so install the ones on the path your entry
point reaches: the bystander simulation needs the BSgenome and VariantAnnotation
group, the efficiency models need the ML group.

`R/yeastedit-package.R` sets `.datatable.aware <- TRUE`, because the files that use
data.table's `:=` inside a package function error on an installed build without it
and work fine under `load_all()`. A problem introduced there only shows up after
installation.

## The cache directory

```r
ye_cache_dir()                                   # resolved path
ye_cache("bystander_consequences.qs")            # a file in it
```

Resolution order, first hit wins: the `dir` argument, then
`options(yeastedit.cache_dir=)`, then `$YEASTEDIT_CACHE_DIR`, then
`tools::R_user_dir("yeastedit", "cache")`.

**It does not fall back to yeastannot's cache, and pointing both packages at one
path is a silent failure, not an error.** yeastannot caches variant annotations
(a reference feature intersected with a variant set — derived, disposable, per
variant set). yeastedit caches CRISPR artifacts keyed by gUID:
`bystander_consequences.qs`, `crispr_tool_scores.csv`, `guide_efficiency_flags.csv`
— tied to a guide universe, not a variant set. When the two were collapsed onto one
path, yeastedit went looking in yeastannot's directory, found nothing, returned
`NULL`, and 23 columns left the callset while the build still reported success. The
long note at the top of `R/edit_cache.R` is the full account.

## What is in `R/`

The file prefix says which layer a file belongs to.

| prefix | what it does |
|---|---|
| `edit_` | the chemistry. `guides_to_variants()` (guide + `editor_spec` → the variant installed, plus the multi-base haplotype when several bases edit), `simulate_bystander_consequences()`, the cache locator |
| `design_` | reads the physical array (`BE_array_101624.qs`) and the Twist order into guide tables: the CBE manifest, the ABE design reference, the annotation universe |
| `callset_` | the big joins. `load_cbe_full_export()` assembles the annotated per-guide universe; `derive_cbe_tables_from_full()` cuts `cbe_df` / `rguide_df` / `randomer_guide_df` out of it; `mark_variant_representative()` picks one guide per focal edit |
| `eff_` | guide-efficiency predictors: the trained LR/XGB flags, OSpred, FORECasT-BE |
| `guide_` | guide-level scorers and features: crisprScore output, SCORE chromatin, off-target search |
| `covar_`, `fit_` | the three exported functions above |

Two guards are worth knowing before you call anything in `edit_`. The design carries
three shapes of `gUID` — 482,717 targeting (`chr_pos_seq_strand`), 993 rguides
(`gUID` is `NA`), and 75 randomers (`rndmer_1016_SEQ_-`) — and a randomer splits on
`_` into four parts exactly like a real gUID. `guides_to_variants()` and
`build_bystander_consequences()` both refuse anything that is not a real coordinate
rather than emitting variants on a chromosome called `rndmer`. And
`guides_to_variants()` checks the genome against the protospacer at every edited
position, because a mis-recorded guide or the wrong build yields a wrong-but-legal
variant that no `REF != ALT` test catches.

## `tools/`

Two scripts, for the features that come from code outside this package.

```sh
Rscript tools/crispr_tool_scores/01_build_scores.R [--n 300] [--out PATH]
Rscript tools/offtarget_load/01_scan.R --cbe-df build/out/cbe_df.qs \
        --out offtarget_load.qs [--cores 16]
```

`crispr_tool_scores` runs RuleSet1, RuleSet3 and CRISPRater out of `crisprScore`
(RuleSet3 through Python via basilisk, in 50,000-guide chunks because one process
over the full set dies without writing). It refuses to write unless all three models
scored: a table carrying two of the three joins as a silently all-NA column, which
has happened. It writes to `ye_cache("crispr_tool_scores.csv")` unless `--out` says
otherwise.

`offtarget_load` is the genome-wide near-cognate scan behind `ot_loose`; about 2–3
hours on 16 cores, `--cbe-df` and `--out` both required. Its header explains why the
count is "all PAM-valid hits minus one" rather than "drop the exact matches", which
is not a detail you want to rediscover.

Neither script reads the screen: they are design-arm artifacts, so they re-run when
the guide universe changes, not when you refit.

## Data

`data/` and `results/` are symlinks into the pipeline repo, made by
`../link_data.sh`, and both are gitignored — the package still carries relative
default paths like `data/arrays/BE_array_101624.qs`, which is why the build pins its
working directory. The only data in git is `inst/extdata/rguide_names.txt`, the 993
non-targeting control names; nothing in `R/` reads it, it is there so the control set
is version-controlled alongside the code that was written against it.
