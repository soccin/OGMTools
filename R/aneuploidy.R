#' Read Bionano whole-chromosome aneuploidy calls
#'
#' `read_aneuploidy()` reads one or more `*_Aneuploidy.txt` files into a
#' tibble with one row per line of the file. It runs two steps, which can
#' also be called on their own:
#'
#' 1. `read_aneuploidy_raw()` returns the files as written: the Bionano
#'    columns `chr`, `types`, `fractChrLen`, `score` and `fractCN`.
#' 2. `tidy_aneuploidy()` puts the standard columns below in front of the
#'    raw columns. It changes and drops no raw column.
#'
#' Rows with a high `score` are calls. What a row with a low `score` means
#' is not known; every row is kept here. [ogm_segments()] applies a cutoff.
#'
#' @section Standard columns:
#' \describe{
#'   \item{`file`}{Path of the file, as given.}
#'   \item{`build`}{The `build` argument. These files name no build.}
#'   \item{`chrom`}{`chr` as a factor with levels `1` to `22`, `X`, `Y`.}
#'   \item{`direction`}{`gain` or `loss`; `NA` for any other `types`.}
#'   \item{`frac_chr_len`}{`fractChrLen`, the fraction of the chromosome
#'     that is consistent with the event.}
#'   \item{`cnf`}{`fractCN`, the likely copy number of the chromosome.}
#' }
#' `score` is a raw column and stays among them.
#'
#' @param path Paths of aneuploidy files. `NA` entries are left out, so the
#'   `aneuploidy` column of [ogm_exports()] can be passed as it is.
#' @param raw Output of `read_aneuploidy_raw()`.
#' @param build `NA`, `"GRCh37"` or `"GRCh38"`: the build of the files.
#' @return A tibble with one row per line; zero rows for a file without
#'   data lines.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' read_aneuploidy(ex$aneuploidy)
#' @export
read_aneuploidy <- function(path, build = NA) {
  build <- check_build(build)
  tidy_aneuploidy(read_aneuploidy_raw(path), build)
}

#' @rdname read_aneuploidy
#' @export
read_aneuploidy_raw <- function(path) read_raw(path, "aneuploidy")

#' @rdname read_aneuploidy
#' @export
tidy_aneuploidy <- function(raw, build = NA) finish(tidy_aneuploidy_notes(raw, build))

# tidy_aneuploidy() as list(table, notes); see messages.R.
tidy_aneuploidy_notes <- function(raw, build = NA) {
  build <- check_build(build)
  builds <- check_raw(raw, "aneuploidy", \(file, rows) build)
  table <- tibble(
    file = raw$file,
    build = builds,
    chrom = tidy_chrom(raw$chr),
    direction = tidy_direction(raw$types),
    frac_chr_len = raw$fractChrLen,
    cnf = raw$fractCN
  ) |>
    add_standard(raw, "aneuploidy")
  notes <- bind_rows(
    chrom_notes(raw$file, list(raw$chr)),
    direction_notes(raw$file, raw$types, "types")
  )
  list(table = table, notes = sort_notes(notes, unique(raw$file)))
}
