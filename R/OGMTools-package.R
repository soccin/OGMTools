#' OGMTools: read and process optical genome mapping data
#'
#' The package turns the text exports of Bionano Access into two tables:
#' one row per structural variant event, and one row per copy number
#' segment.
#'
#' It has three layers:
#'
#' | Layer | Functions | Result |
#' |---|---|---|
#' | Output | [ogm_exports()], [ogm_events()], [ogm_segments()] | Inventory of the exports, SV events, copy number segments |
#' | Tidy | [tidy_smap()], [tidy_cnv()], [tidy_aneuploidy()] | Standard columns in front of the raw columns |
#' | Raw | [read_smap_raw()], [read_cnv_raw()], [read_aneuploidy_raw()] | The files as written |
#'
#' [read_smap()], [read_cnv()] and [read_aneuploidy()] run the raw and the
#' tidy step. [cnv_merge()] merges neighboring segments.
#'
#' A value that the documented rules do not determine is `NA`. The package
#' stops on input it does not know.
#'
#' @keywords internal
#' @import dplyr
#' @import stringr
#' @importFrom purrr discard list_c list_rbind list_transpose map map2 map_chr
#' @importFrom purrr map_int map_lgl pmap reduce set_names
#' @importFrom readr read_lines
#' @importFrom rlang .data .env
#' @importFrom tibble as_tibble tibble
#' @importFrom utils head tail
"_PACKAGE"
