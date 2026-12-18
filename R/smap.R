# Standard name = Bionano column, for the columns tidy_smap() renames.
SMAP_NAMES <- c(
  sv_id = "SmapEntryID", svtype_raw = "Type", vaf = "VAF",
  confidence = "Confidence", ctrl_pct = "Present_in_%_of_BNG_control_samples",
  genes = "OverlapGenes", fusion = "PutativeGeneFusion"
)

#' Read Bionano structural variant calls
#'
#' `read_smap()` reads one or more `*_Annotated_SV.smap` exports into a
#' tibble with one row per call. It runs two steps, which can also be
#' called on their own:
#'
#' 1. `read_smap_raw()` returns the files as written: every Bionano column
#'    under its original name, numeric columns as doubles, text columns as
#'    character, `-` and `NA` as missing. The marker value `-1` is left as
#'    it is.
#' 2. `tidy_smap()` puts the standard columns below in front. The Bionano
#'    columns `SmapEntryID`, `Type`, `VAF`, `Confidence`,
#'    `Present_in_%_of_BNG_control_samples`, `OverlapGenes` and
#'    `PutativeGeneFusion` are renamed to their standard names. All other
#'    Bionano columns follow unchanged, including the ones the breakends,
#'    `svlen` and `build` are computed from.
#'
#' Files with different column sets (Rare Variant Analysis exports have 49
#' columns, De novo and Guided Assembly exports 52) can be read together;
#' a column missing from a file is `NA` for its rows.
#'
#' The `Sample` column of a smap is not a reliable sample name. Derive one
#' from `file`, for example
#' `mutate(sample = fs::path_file(fs::path_dir(file)))`.
#'
#' @section Standard columns:
#' \describe{
#'   \item{`file`}{Path of the file the call was read from.}
#'   \item{`sv_id`}{`SmapEntryID`; unique within a file.}
#'   \item{`chrom1`, `pos1`, `strand1`, `chrom2`, `pos2`, `strand2`}{The
#'     two breakends. Chromosomes are factors with levels `1` to `22`,
#'     `X`, `Y`. Positions are rounded to integers. The breakend that is
#'     lower in the genome comes first, whatever the order in the file.
#'     Strands are the two halves of `Orientation`, which Bionano gives
#'     for translocations only, and stay with their breakend. `chrom2` and
#'     `pos2` are missing for calls with one breakpoint
#'     (`inversion_partial`).}
#'   \item{`svtype`}{`DEL`, `DUP`, `INS`, `INV` or `TRA`.
#'     `duplication_inverted` is an `INV`.}
#'   \item{`svtype_raw`}{Bionano `Type`.}
#'   \item{`svlen`}{`SVsize` as an integer; missing for translocations.}
#'   \item{`vaf`, `confidence`}{`VAF` and `Confidence`; `-1` is missing.
#'     Bionano gives most duplications a `Confidence` of `-1`, so their
#'     `confidence` is `NA`.}
#'   \item{`ctrl_pct`}{`Present_in_%_of_BNG_control_samples`; `-1` is
#'     missing.}
#'   \item{`genes`, `fusion`}{`OverlapGenes` and `PutativeGeneFusion`, as
#'     `;`-separated lists. See [sv_genes()] and [sv_fusions()].}
#'   \item{`build`}{Genome build named in `ISCN`, for example `GRCh37`.}
#' }
#'
#' @param path Paths of `.smap` files. `NA` entries are skipped, so the
#'   `smap` column of [ogm_exports()] can be passed as it is.
#' @param raw Output of `read_smap_raw()`.
#' @return A tibble with one row per SV call.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' sv <- read_smap(ex$smap)
#' dplyr::count(sv, build, svtype)
#'
#' # the same in two steps
#' identical(sv, tidy_smap(read_smap_raw(ex$smap)))
#' @export
read_smap <- function(path) tidy_smap(read_smap_raw(path))

#' @rdname read_smap
#' @export
read_smap_raw <- function(path) read_bionano(path, "^#h ")

#' @rdname read_smap
#' @export
tidy_smap <- function(raw) {
  raw |>
    rename(all_of(SMAP_NAMES)) |>
    mutate(
      swap = RefcontigID2 > 0 & (RefcontigID1 > RefcontigID2 |
        (RefcontigID1 == RefcontigID2 & RefStartPos > RefEndPos)),
      side = if_else(swap, 3L, 1L),
      sv_id = as.integer(sv_id),
      chrom1 = bionano_chrom(if_else(swap, RefcontigID2, RefcontigID1)),
      pos1 = bionano_int(if_else(swap, RefEndPos, RefStartPos)),
      strand1 = str_sub(Orientation, side, side),
      chrom2 = bionano_chrom(if_else(swap, RefcontigID1, RefcontigID2)),
      pos2 = bionano_int(if_else(swap, RefStartPos, RefEndPos)),
      strand2 = str_sub(Orientation, 4L - side, 4L - side),
      svtype = case_when(
        str_detect(svtype_raw, "deletion") ~ "DEL",
        str_detect(svtype_raw, "inversion|duplication_inverted") ~ "INV",
        str_detect(svtype_raw, "duplication") ~ "DUP",
        str_detect(svtype_raw, "insertion") ~ "INS",
        str_detect(svtype_raw, "translocation") ~ "TRA"
      ),
      svlen = bionano_int(SVsize),
      across(c(vaf, confidence, ctrl_pct), \(x) na_if(x, -1))
    ) |>
    mutate(build = first(str_extract(ISCN, "GRCh\\d+"), na_rm = TRUE), .by = file) |>
    select(file, sv_id, chrom1, pos1, strand1, chrom2, pos2, strand2, svtype,
           svtype_raw, svlen, vaf, confidence, ctrl_pct, genes, fusion, build,
           everything(), -swap, -side)
}
