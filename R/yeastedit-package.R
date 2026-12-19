#' @keywords internal
"_PACKAGE"

## See yeastannot's equivalent. Three files here use data.table's `:=` inside
## package functions -- callset_cbe_export_table.R,
## callset_mark_variant_representative.R and guide_off_target.R -- and without this
## flag data.table errors on an installed build. devtools::load_all() hides it, so
## the failure only appears after R CMD INSTALL.
.datatable.aware <- TRUE

## `%||%` is base R only from 4.4.0, and DESCRIPTION still says R (>= 4.1.0). The
## efficiency models use it, so on 4.1-4.3 fit_xgboost() and
## fit_xgboost_regression() failed with "could not find function". Defined here
## rather than raising the R requirement, which would be a heavier promise than the
## two uses justify. Base R's definition, so it is a no-op on 4.4 and later.
`%||%` <- function(x, y) if (is.null(x)) y else x

#' @importFrom magrittr %>%
NULL
