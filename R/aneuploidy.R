#' Read Bionano whole-chromosome aneuploidy calls
#'
#' `read_aneuploidy()` reads one or more `*_Aneuploidy.txt` exports into a
#' tibble with one row per call. It runs two steps, which can also be
#' called on their own:
#'
#' 1. `read_aneuploidy_raw()` returns the files as written: the Bionano
#'    columns `chr`, `types`, `fractChrLen`, `score` and `fractCN`.
#' 2. `tidy_aneuploidy()` replaces them with the standard columns below.
#'
#' @section Standard columns:
#' \describe{
#'   \item{`file`}{Path of the file the call was read from.}
#'   \item{`chrom`}{`chr` as a factor with levels `1` to `22`, `X`, `Y`.}
#'   \item{`direction`}{`types`: `gain` or `loss`.}
#'   \item{`frac_chr_len`}{`fractChrLen`, the fraction of the chromosome
#'     the call covers.}
#'   \item{`cnf`}{`fractCN`, the fractional copy number.}
#'   \item{`score`}{`score`.}
#' }
#'
#' @param path Paths of aneuploidy files. `NA` entries are skipped, so the
#'   `aneuploidy` column of [ogm_exports()] can be passed as it is.
#' @param raw Output of `read_aneuploidy_raw()`.
#' @return A tibble with one row per call; zero rows for files without
#'   calls.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' read_aneuploidy(ex$aneuploidy)
#' @export
read_aneuploidy <- function(path) tidy_aneuploidy(read_aneuploidy_raw(path))

#' @rdname read_aneuploidy
#' @export
read_aneuploidy_raw <- function(path) read_bionano(path, "^#(?=chr\t)")

#' @rdname read_aneuploidy
#' @export
tidy_aneuploidy <- function(raw) {
  raw |>
    mutate(
      chrom = bionano_chrom(chr), direction = types,
      frac_chr_len = fractChrLen, cnf = fractCN,
      .keep = "unused", .after = file
    )
}

#' Turn aneuploidy calls into copy number segments
#'
#' Gives each whole-chromosome call a `start` of 1 and an `end` equal to
#' the chromosome length, so the calls can be bound to the segments from
#' [read_cnv()] and merged with [cnv_merge()].
#'
#' @param aneuploidy Calls from [read_aneuploidy()].
#' @param fai Path of the FASTA index (`.fai`) of the reference the data
#'   were mapped to; any tab-separated file with chromosome names and
#'   lengths in its first two columns works. Chromosome names may carry a
#'   `chr` prefix.
#' @return `aneuploidy` with `start` and `end` added after `chrom`. `end`
#'   is `NA` for a chromosome the index does not list.
#' @examples
#' dir <- system.file("extdata", package = "OGMTools")
#' ex <- ogm_exports(dir) |> dplyr::filter(build == "GRCh37")
#' whole <- read_aneuploidy(ex$aneuploidy) |>
#'   aneuploidy_as_cnv(fs::path(dir, "GRCh37.fa.fai"))
#' whole
#'
#' # segments and whole chromosomes of one sample in one table
#' dplyr::bind_rows(segment = read_cnv(ex$cnv), chromosome = whole, .id = "source") |>
#'   dplyr::mutate(sample = fs::path_file(fs::path_dir(file))) |>
#'   cnv_merge(by = sample)
#' @export
aneuploidy_as_cnv <- function(aneuploidy, fai) {
  len <- read_tsv(fai, col_names = FALSE, col_types = cols_only(X1 = "c", X2 = "i"), progress = FALSE) |>
    mutate(across(1, \(name) str_remove(name, "^chr"))) |>
    deframe()
  aneuploidy |>
    mutate(start = 1L, end = unname(len[as.character(chrom)]), .after = chrom)
}
