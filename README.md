# yeastedit

`yeastedit` is an R package for predicting the variants a guide can introduce
and calculating guide-level covariates for growth analyses. These covariates
capture potential bystander edits outside the canonical editing window and
potential off-target sites elsewhere in the genome.

Start with the three functions below if you are working with manuscript
results. To trace how a designed guide was assigned a variant, go to
[Building the annotated guide table](#building-the-annotated-guide-table).
[yeastannot](https://github.com/theboocock/yeastannot) supplies the reference
and variant annotations. [screenfit](https://github.com/theboocock/screenfit)
supplies the experimental estimates joined to that table.

## Functions used in the manuscript

| Exported function | Output |
| --- | --- |
| `attach_tiered_burden_z()` | Three standardized counts of editable cytosines outside the canonical window |
| `attach_offtarget_flags()` | Two binary indicators of potential off-target sites |
| `fit_gene_level_with_controls()` | Gene-level growth effects estimated with a weighted fixed-effects model in `fixest` that includes both sets of covariates |

### Bystander edits

We grouped protospacer positions by the observed correlation between the
presence of a cytosine at each position and the measured growth effect.
For each guide, `attach_tiered_burden_z()` counts editable cytosines in each
group and standardizes the counts across guides. Positions 4–8 form the
canonical editing window and are excluded from all three counts.

| Covariate | Protospacer positions |
| --- | --- |
| `burden_high_z` | 10 and 16 |
| `burden_other_z` | 3, 9, 11 and 12 |
| `burden_outer_z` | All other scanned positions outside the canonical window |

### Off-target sites

| Indicator | Set to 1 when |
| --- | --- |
| `ot_strict` | A second genomic site matches the seed and PAM exactly (`guidePAM12PMcount > 1`). |
| `ot_loose` | At least one additional site has three or fewer mismatches and an adjacent NGG or NAG PAM (`n_near_le3 > 0`). |

Both indicators retain their 0/1 coding so each coefficient estimates the
adjusted difference between guides with and without the corresponding match.

`attach_offtarget_flags()` requires the path to the [off-target scan](#off-target-scan)
and stops if the file is missing. Setting `ot_loose` to zero for every guide
would silently remove it from the adjusted model.

## Installation

For use from R, install the two project packages in dependency order.

```r
remotes::install_github("theboocock/yeastannot")
remotes::install_github("theboocock/yeastedit")
```

For a local installation, install the dependencies below, then run the following
command from the root of the `yeastedit` checkout.

```sh
R CMD INSTALL .
```

| Dependency group | Packages |
| --- | --- |
| `Imports` | `data.table`, `dplyr`, `magrittr`, `qs2`, `readr`, `yeastannot` |
| `Suggests` | `Biostrings`, `fixest`, `GenomicRanges`, `glmnet`, `IRanges`, `S4Vectors`, `xgboost` |
| Used in `R/` but absent from `DESCRIPTION` | `BSgenome`, `BSgenome.Scerevisiae.UCSC.sacCer3`, `VariantAnnotation`, `GenomeInfoDb`, `rtracklayer`, `tibble`, `tidyr`, `stringr`, `gtools`, `pROC`, `PRROC` |

Install additional dependencies for the functions you use. For example,
gene-level fitting requires `fixest`, and bystander simulation requires
the reference genome packages and `VariantAnnotation`.

### Data paths

Run `../link_data.sh` to create the gitignored `data/` and `results/` symlinks
to the pipeline repository. Run scripts from the package root so relative
paths such as `data/arrays/BE_array_101624.qs` resolve correctly.

The only data file tracked in Git is `inst/extdata/rguide_names.txt`. It lists
the 993 non-targeting controls. The `make rguides` target in `screenfit` reads
this file directly, so keep the two checkouts side by side.

### Cache configuration

**Use separate cache directories for `yeastedit` and `yeastannot`.**
`yeastedit` keys cached files by guide ID (`gUID`), whereas `yeastannot` keys
annotations by variant set. Sharing a directory can cause a lookup to return
`NULL` and leave columns out of the final table without stopping the build.
See `R/edit_cache.R` for details.

From a checkout loaded with `devtools::load_all()`, inspect the cache with

```r
ye_cache_dir()
ye_cache("bystander_consequences.qs")
```

The first available setting determines the cache directory.

1. The `dir` argument
2. The R option `yeastedit.cache_dir`
3. The environment variable `YEASTEDIT_CACHE_DIR`
4. `tools::R_user_dir("yeastedit", "cache")`

`yeastedit` never falls back to the `yeastannot` cache. Other cached files
include `crispr_tool_scores.csv` and `guide_efficiency_flags.csv`.

## Building the annotated guide table

The design script `base_editor_manifest/build/01_design_arm.R` loads both
packages with `devtools::load_all()` and calls three functions in sequence.

1. `load_array_manifest()` reads the guide design.
2. `build_bystander_consequences()` predicts the consequences of potential bystander edits.
3. `load_cbe_full_export()` combines the design and annotations into `cbe_full_export.qs`.

The manuscript build took about 16 minutes and produced 483,785 rows and
247 columns. Each row represents one design entry. The table contains no
fitness measurements.

| Entry type | Rows | `gUID` format |
| --- | ---: | --- |
| Targeting guide | 482,717 | `chr_pos_seq_strand` |
| Non-targeting control (rguide) | 993 | `NA` |
| Randomer | 75 | `rndmer_1016_SEQ_-` |

Randomers have the same number of underscore-separated fields as targeting
guides. Both `guides_to_variants()` and `build_bystander_consequences()`
require valid genomic coordinates to prevent randomers from being treated
as genomic targets.

`guides_to_variants()` also checks the protospacer against the reference
genome at every edited position. This catches guide sequence errors and
genome build mismatches that can pass a simple `REF != ALT` check.

## Computing guide features

Both scripts in `tools/` use the guide design alone. Rerun them when the
guide set changes. Refitting the same screen does not require a new scan.

### Guide scores

```sh
Rscript tools/crispr_tool_scores/01_build_scores.R
```

The script runs RuleSet1, RuleSet3 and CRISPRater through `crisprScore`.
Use `--n 300` for a smaller run or `--out PATH` to override the default
output, `ye_cache("crispr_tool_scores.csv")`.

RuleSet3 runs in Python through `basilisk` in batches of 50,000 guides to
avoid failures on the full design. The script writes output only when all
three models return scores, preventing an entirely missing score column
after the join.

### Off-target scan

```sh
Rscript tools/offtarget_load/01_scan.R \
  --cbe-df ../base_editor_manifest/build/out/cbe_df.qs \
  --out offtarget_load.qs \
  --cores 16
```

Both `--cbe-df` and `--out` are required. The scan takes about 2–3 hours
on 16 cores. It counts all PAM-compatible hits within the mismatch threshold
and subtracts one for the intended target. This retains additional exact
matches elsewhere in the genome. Pass the output path to
`attach_offtarget_flags()` to calculate `ot_loose`.

## Source code and documentation

| Files in `R/` | Responsibilities |
| --- | --- |
| `edit_*` | Predict edits and multi-base haplotypes from guides and an `editor_spec`, simulate bystander consequences with `simulate_bystander_consequences()` and locate cached files. |
| `design_*` | Read `BE_array_101624.qs` and the Twist order to build the CBE manifest, ABE design reference and set of guides for annotation. |
| `callset_*` | Assemble the annotated table, derive `cbe_df`, `rguide_df` and `randomer_guide_df` with `derive_cbe_tables_from_full()`, and select one guide per focal edit with `mark_variant_representative()`. |
| `eff_*` | Predict guide efficiency using logistic regression, XGBoost, OSpred and FORECasT-BE. |
| `guide_*` | Process `crisprScore` output, SCORE chromatin features and off-target matches. |
| `covar_*`, `fit_*` | Calculate guide covariates and fit the gene-level model. |

The installed package exports only the three functions listed above.
The hand-written `NAMESPACE` differs from the 15 `@export` tags in the
source. The manuscript build uses `devtools::load_all()`, which also makes
internal functions available. For example, use `yeastedit:::ye_cache_dir()`
to inspect the cache from an installed copy.

The package has no generated help pages. See the roxygen comments in
`R/` for function documentation. Four of the 25 files lack these comments,
namely `design_twist_array.R`, `edit_legacy_helpers.R`, `eff_forecast_be.R`
and `guide_off_target.R`.

When changing functions that use `data.table`'s `:=`, test the installed
package as well as the checkout. These functions rely on
`.datatable.aware <- TRUE` in `R/yeastedit-package.R`. Removing that setting
can break the installed package even when tests under `load_all()` pass.
