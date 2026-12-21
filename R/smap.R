#' Read Bionano structural variant calls
#'
#' `read_smap()` reads one or more `*_Annotated_SV.smap` files into a
#' tibble with one row per call. It runs two steps, which can also be
#' called on their own:
#'
#' 1. `read_smap_raw()` returns the files as written: every Bionano column
#'    under its own name, with the types the file declares. An empty field,
#'    `-` and `NA` are missing. `-1` is left as it is.
#' 2. `tidy_smap()` puts the standard columns below in front of the raw
#'    columns. It changes and drops no raw column.
#'
#' The files are read strictly. A damaged file, a smap version that the
#' package does not know, a missing required column or a genome build that
#' cannot be read is an error, and nothing is returned.
#'
#' An `inversion_partial` row is the second line of an inversion record. It
#' is folded into the `inversion` row it is linked to, so the tidy table can
#' have fewer rows than the raw table. An inversion row that is not part of
#' a valid record keeps its own row, with `NA` strands and a warning.
#'
#' @section Standard columns:
#' \describe{
#'   \item{`file`}{Path of the file, as given.}
#'   \item{`smap_version`, `pipeline`}{From the header of the file.}
#'   \item{`sv_id`}{`SmapEntryID`; unique within a file.}
#'   \item{`svtype`}{`DEL`, `INS`, `DUP`, `INV`, `TRA`, or `NA` for a
#'     `Type` without a rule. `duplication_inverted` is `DUP`.}
#'   \item{`svtype_raw`}{`Type`.}
#'   \item{`build`}{`GRCh37` or `GRCh38`, read from `ISCN` and
#'     `UCSC_web_link1`.}
#'   \item{`chrom1`, `pos1`, `chrom2`, `pos2`}{The two positions.
#'     Chromosomes are factors with levels `1` to `22`, `X`, `Y`. Positions
#'     are integers, rounded half up. For a translocation the breakend that
#'     is lower in the genome comes first. For an insertion or a deletion
#'     the positions are the labels on both sides of the event, not its
#'     breakpoints.}
#'   \item{`strand1`, `strand2`}{`+` when the map carries the reference
#'     below the position, `-` when it carries it above: `+`/`-` is the
#'     junction of a deletion, `-`/`+` of a tandem duplication, `+`/`+` and
#'     `-`/`-` of an inversion. Given for inversion records and for the
#'     translocations of smap 0.91 and 0.92. `NA` for every translocation
#'     of a smap 0.9 file, because no document gives a rule that holds for
#'     these files.}
#'   \item{`svlen`}{`SVsize` as an integer; `NA` for translocations.}
#'   \item{`confidence`, `vaf`, `ctrl_pct`}{`Confidence`, `VAF` and
#'     `Present_in_%_of_BNG_control_samples`; `-1` is `NA`. A missing
#'     confidence does not mean a bad call.}
#'   \item{`genes`, `fusion`}{`OverlapGenes` and `PutativeGeneFusion`,
#'     unchanged.}
#'   \item{`link_id`}{`LinkID`; `NA` for no link.}
#'   \item{`link_start`, `link_end`}{Positions of the other row of a valid
#'     inversion record.}
#'   \item{`masked`, `low_confidence`, `poor_support`}{The three filters of
#'     Bionano's VCF converter, as flags. The package filters nothing.}
#' }
#'
#' @param path Paths of `.smap` files. `NA` entries are left out, so the
#'   `smap` column of [ogm_exports()] can be passed as it is.
#' @param raw Output of `read_smap_raw()`.
#' @return A tibble. `read_smap_raw()` returns one row per data line;
#'   `tidy_smap()` and `read_smap()` one row per call.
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
read_smap_raw <- function(path) read_raw(path, "smap")

#' @rdname read_smap
#' @export
tidy_smap <- function(raw) finish(tidy_smap_notes(raw))

ORIENTATIONS <- c("+/+", "+/-", "-/+", "-/-")
INTERVAL_TYPES <- c("inversion", "inversion_nbase", "inversion_repeat")
TRA_TYPES <- c(
  "translocation_interchr", "translocation_intrachr",
  "trans_interchr_common", "trans_intrachr_common",
  "trans_interchr_overlap", "trans_intrachr_overlap",
  "trans_interchr_segdupe", "trans_intrachr_segdupe"
)

# tidy_smap() as list(table, notes); see messages.R.
tidy_smap_notes <- function(raw) {
  build <- check_raw(raw, "smap", stated_build)
  file <- raw$file
  type <- raw$Type
  svtype <- tidy_svtype(type)
  class <- smap_class(raw$smap_version, raw$pipeline)
  id <- as.integer(raw$SmapEntryID)
  chrom_a <- tidy_chrom(raw$RefcontigID1)
  chrom_b <- tidy_chrom(raw$RefcontigID2)
  start <- tidy_pos(raw$RefStartPos)
  end <- tidy_pos(raw$RefEndPos)

  record <- inversion_records(
    tibble(file, id, link = raw$LinkID, type, chrom = chrom_a, start, end)
  )
  role <- record$role
  tra <- svtype %in% "TRA"
  swapped <- is_swapped(raw)
  oriented <- raw$Orientation %in% ORIENTATIONS
  known <- tra & oriented & class == "checked"
  # T2, T3: `+` is side below, `-` side above. For the second breakend of
  # the file the sign means the opposite side.
  sign_a <- str_sub(raw$Orientation, 1, 1)
  sign_b <- str_sub(raw$Orientation, 3, 3)
  strand_a <- if_else(known, sign_a, NA)
  strand_b <- if_else(known, if_else(sign_b == "+", "-", "+"), NA)

  table <- tibble(
    file, smap_version = raw$smap_version, pipeline = raw$pipeline,
    sv_id = id, svtype, svtype_raw = type, build,
    chrom1 = if_else(swapped, chrom_b, chrom_a),
    # Positions: I3 for the rows of a record, T1 for a swapped row.
    pos1 = case_when(
      role == "interval" ~ pmin(start, record$link_start),
      role == "upper" ~ record$link_end,
      swapped ~ end,
      .default = start
    ),
    # Strands: I7 for the rows of a record, T2 for translocations.
    strand1 = case_when(
      role == "interval" & record$link_start > end ~ "+",
      role == "interval" ~ "-",
      role == "lower" ~ "+",
      role == "upper" ~ "-",
      swapped ~ strand_b,
      .default = strand_a
    ),
    chrom2 = if_else(swapped | !is.na(role), chrom_a, chrom_b),
    pos2 = case_when(
      role == "interval" ~ pmax(end, record$link_start),
      role == "lower" ~ record$link_start,
      swapped ~ start,
      .default = end
    ),
    strand2 = case_when(
      !is.na(role) ~ .data$strand1,
      swapped ~ strand_a,
      .default = strand_b
    ),
    svlen = if_else(tra, NA, tidy_pos(raw$SVsize)),
    confidence = if_else(raw$Confidence < 0, NA, raw$Confidence),
    vaf = optional_number(raw, "VAF"),
    ctrl_pct = optional_number(raw, "Present_in_%_of_BNG_control_samples"),
    genes = optional_text(raw, "OverlapGenes"),
    fusion = optional_text(raw, "PutativeGeneFusion"),
    link_id = as.integer(na_if(raw$LinkID, -1)),
    link_start = record$link_start, link_end = record$link_end,
    masked = str_detect(str_replace_na(type), "masked|segdupe|common|nbase") &
      !type %in% "inversion_nbase",
    low_confidence = case_when(
      svtype %in% c("INV", "TRA") ~ .data$confidence < 0.02,
      !is.na(svtype) ~ .data$confidence < 0
    ),
    poor_support = support_flag(raw, "Found_in_self_molecules") |
      support_flag(raw, "Fail_assembly_chimeric_score")
  ) |>
    add_standard(raw, "smap") |>
    vctrs::vec_slice(!role %in% "partial")

  notes <- smap_notes(raw, svtype, class,
                      bad_tra = tra & !oriented,
                      bad_inv = svtype %in% "INV" & is.na(role))
  list(table = table, notes = sort_notes(notes, unique(file)))
}

# S9, S10. A number column that a file need not have.
optional_number <- function(raw, name) {
  na_if(as.double(raw_column(raw, name, NA_real_)), -1)
}

optional_text <- function(raw, name) as.character(raw_column(raw, name, NA_character_))

# V1 to V8.
tidy_svtype <- function(type) {
  case_when(
    str_detect(type, "^insertion(_|$)") ~ "INS",
    str_detect(type, "^deletion(_|$)") ~ "DEL",
    type %in% c("duplication", "duplication_split", "duplication_inverted") ~ "DUP",
    type %in% c(INTERVAL_TYPES, "inversion_partial", "inversion_paired") ~ "INV",
    type %in% TRA_TYPES ~ "TRA"
  )
}

# T1. TRUE for a translocation row whose first breakend in the file is the
# higher one, FALSE when the order cannot be told. Uses raw columns only,
# so `raw` can be a tidy table as well.
is_swapped <- function(raw) {
  a <- as.integer(tidy_chrom(raw$RefcontigID1))
  b <- as.integer(tidy_chrom(raw$RefcontigID2))
  start_higher <- tidy_pos(raw$RefStartPos) > tidy_pos(raw$RefEndPos)
  higher <- a > b | (a == b & start_higher)
  tidy_svtype(raw$Type) %in% "TRA" & coalesce(higher, FALSE)
}

# I1, I2. The part each row has in a valid record, NA for every other row:
# `interval` and `partial` in an inversion record, `lower` and `upper` in a
# paired record. `link_start` and `link_end` are the partner's positions.
inversion_records <- function(rows) {
  mate <- vctrs::vec_match(
    tibble(file = rows$file, id = rows$link),
    tibble(file = rows$file, id = as.double(rows$id))
  )
  partner <- vctrs::vec_slice(rows, mate)
  linked <- mate != seq_along(mate) & partner$link == rows$id &
    rows$chrom == partner$chrom
  ordered <- rows$start <= rows$end
  outside <- partner$start < rows$start | partner$start > rows$end
  # I3, D28: the lower row of a paired record.
  first <- rows$start < partner$start |
    (rows$start == partner$start & rows$id < partner$id)
  apart <- if_else(first, rows$end <= partner$start, partner$end <= rows$start)
  paired <- linked & ordered & apart & partner$start <= partner$end &
    rows$type == "inversion_paired" & partner$type == "inversion_paired"

  role <- case_when(
    linked & ordered & outside & rows$type %in% INTERVAL_TYPES &
      partner$type == "inversion_partial" ~ "interval",
    paired & first ~ "lower",
    paired ~ "upper"
  )
  # `linked` matters here: a second partial that names the interval row,
  # which names another partial, is not in the record.
  folded <- linked & rows$type == "inversion_partial" & role[mate] == "interval"
  role <- if_else(folded, "partial", role, missing = role)
  tibble(
    role,
    link_start = if_else(is.na(role), NA, partner$start),
    link_end = if_else(is.na(role), NA, partner$end)
  )
}

# F3. The values of the two conditions of `poor_support`.
SUPPORT <- list(
  Found_in_self_molecules = c(no = TRUE, yes = FALSE),
  Fail_assembly_chimeric_score = c(
    fail = TRUE, failure = TRUE, pass = FALSE, not_applicable = FALSE
  )
)

support_flag <- function(raw, column) {
  unname(SUPPORT[[column]][optional_text(raw, column)])
}

# The warnings of tidy_smap().
# SPEC: I2 uses neither RefcontigID2 nor RefEndPos of a folded
# `inversion_partial` row, and WRN-02 and WRN-15 make no exception for such
# a row. The warnings cover every raw row, so nothing odd goes unnamed.
smap_notes <- function(raw, svtype, class, bad_tra, bad_inv) {
  file <- raw$file
  ids <- \(rows) msg_list(raw$SmapEntryID[rows])
  bind_rows(
    note_rows(file, class == "not checked", 1, \(f, rows) {
      version <- raw$smap_version[rows[1]]
      pipeline <- raw$pipeline[rows[1]]
      str_glue("{f}: smap version {version} with pipeline '{pipeline}' has not been checked; ",
               "translocation strands are NA. See SPEC section 3, R6.")
    }),
    chrom_notes(file, list(raw$RefcontigID1, raw$RefcontigID2)),
    note_rows(file, is.na(svtype) & !raw$Type %in% c("end", "complex"), 3, \(f, rows) {
      str_glue("{f}: Type value(s) without a rule, svtype is NA: {msg_list(raw$Type[rows])}")
    }),
    note_rows(file, bad_tra, 4, \(f, rows) {
      str_glue("{f}: {length(rows)} translocation row(s) with a missing or invalid Orientation, ",
               "strands are NA: SmapEntryID {ids(rows)}")
    }),
    note_rows(file, bad_inv, 5, \(f, rows) {
      str_glue("{f}: {length(rows)} inversion row(s) not in a valid record, ",
               "kept with NA strands: SmapEntryID {ids(rows)}")
    }),
    map(names(SUPPORT), \(column) {
      value <- optional_text(raw, column)
      odd <- !is.na(value) & !value %in% names(SUPPORT[[column]])
      note_rows(file, odd, 6, col = match(column, names(raw)), \(f, rows) {
        str_glue("{f}: value(s) of {column} without a rule: {msg_list(value[rows])}")
      })
    }),
    map(c("RefStartPos", "RefEndPos", "SVsize", "Confidence"), \(column) {
      note_rows(file, odd_negative(raw[[column]]), 15, col = match(column, names(raw)), \(f, rows) {
        str_glue("{f}: {length(rows)} negative value(s) other than -1 in {column} ",
                 "set to NA: SmapEntryID {ids(rows)}")
      })
    })
  )
}
