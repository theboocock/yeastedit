#' @keywords internal
"_PACKAGE"

## See yeastannot's equivalent: 18 of the files here use data.table's `:=` inside
## package functions, and without this flag data.table errors on an installed
## build. devtools::load_all() hides it.
.datatable.aware <- TRUE

#' @importFrom magrittr %>%
NULL
