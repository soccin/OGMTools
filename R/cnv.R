#' Read Bionano copy number segments
#'
#' `read_cnv()` reads one or more `*_CNV.txt` or `*_Annotated_CNV.txt`
#' exports into a tibble with one row per segment. It runs two steps,
#' which can also be called on their own:
#'
#' 1. `read_cnv_raw()` returns the files as written: every Bionano column
#'    under its original name, numeric columns as doubles, text columns as
#'    character, `-` and `NA` as missing.
#' 2. `tidy_cnv()` replaces the columns named below with the standard
#'    columns and puts them in front. All other Bionano columns follow
#'    under their original names.
#'
#' The two flavors can be read together. Two quantities have different
#' column names in different files, and each name is kept as its own
#' column, `NA` where a file lacks it:
#'
#' * the segment length, `Width` or `Size`, which is `end - start + 1`;
#' * the change in copy number relative to the expected copy number,
#'   `AlleleFreq`, `VAF` or `CNFoldChange`. On autosomes it is
#'   `abs(cnf - 2) / 2`. `dplyr::coalesce()` joins the three columns.
#'
#' @section Standard columns:
#' \describe{
#'   \item{`file`}{Path of the file the segment was read from.}
#'   \item{`chrom`}{`Chromosome` as a factor with levels `1` to `22`, `X`,
#'     `Y`.}
#'   \item{`start`, `end`}{`Start` and `End` as integers.}
#'   \item{`direction`}{`Type`: `gain` or `loss`.}
#'   \item{`cnf`}{`fractionalCopyNumber`.}
#'   \item{`tcn`}{`CopyNumber` as an integer.}
#'   \item{`confidence`}{`Confidence`.}
#' }
#'
#' @param path Paths of CNV files. `NA` entries are skipped, so the `cnv`
#'   column of [ogm_exports()] can be passed as it is.
#' @param raw Output of `read_cnv_raw()`.
#' @return A tibble with one row per segment; zero rows for files without
#'   calls.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' cnv <- read_cnv(ex$cnv)
#' dplyr::count(cnv, chrom, direction)
#' @export
read_cnv <- function(path) tidy_cnv(read_cnv_raw(path))

#' @rdname read_cnv
#' @export
read_cnv_raw <- function(path) read_bionano(path, "^#(?=Id\t)")

#' @rdname read_cnv
#' @export
tidy_cnv <- function(raw) {
  raw |>
    mutate(
      chrom = bionano_chrom(Chromosome), start = as.integer(Start),
      end = as.integer(End), direction = Type, cnf = fractionalCopyNumber,
      tcn = as.integer(CopyNumber), confidence = Confidence,
      .keep = "unused", .after = file
    )
}

#' Merge neighboring copy number segments
#'
#' Segments of one sample, chromosome and direction that overlap, touch
#' or lie less than `gap` bp apart become one segment. Uses
#' [IRanges::reduce()].
#'
#' @param cnv Segments from [read_cnv()], or any table with `chrom`,
#'   `direction`, `start` and `end`, such as the output of
#'   [aneuploidy_as_cnv()].
#' @param gap Segments separated by fewer than `gap` bp are merged. The
#'   default is 500 kb.
#' @param by Columns that identify a sample (tidy-select). The default,
#'   `file`, suits segments from [read_cnv()] alone. Segments and
#'   aneuploidy calls of one sample come from different files, so name a
#'   sample column to merge them with each other.
#' @return A tibble with the `by` columns, `chrom`, `direction`, `start`,
#'   `end` and `size` (bp), one row per merged segment.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' cnv <- read_cnv(ex$cnv)
#' cnv_merge(cnv)
#' cnv_merge(cnv, gap = 3e7)
#' @export
cnv_merge <- function(cnv, gap = 5e5, by = file) {
  cnv |>
    reframe(
      as.data.frame(IRanges::reduce(IRanges::IRanges(start, end), min.gapwidth = gap)),
      .by = c({{ by }}, chrom, direction)
    ) |>
    rename(size = width)
}
