#' Read Bionano copy number segments
#'
#' `read_cnv()` reads one or more `*_CNV.txt` or `*_Annotated_CNV.txt`
#' files into a tibble with one row per segment. It runs two steps, which
#' can also be called on their own:
#'
#' 1. `read_cnv_raw()` returns the files as written: every Bionano column
#'    under its own name. An empty field, `-` and `NA` are missing.
#' 2. `tidy_cnv()` puts the standard columns below in front of the raw
#'    columns. It changes and drops no raw column.
#'
#' An annotated file states its genome build. A plain `*_CNV.txt` file does
#' not: its build is the `build` argument. [ogm_segments()] passes the
#' build of the export.
#'
#' Gain and loss are relative to the baseline of the sample, not absolute
#' copy number states.
#'
#' @section Standard columns:
#' \describe{
#'   \item{`file`}{Path of the file, as given.}
#'   \item{`cnv_id`}{`Id`; unique within a file.}
#'   \item{`build`}{Genome build, see above.}
#'   \item{`chrom`}{`Chromosome` as a factor with levels `1` to `22`, `X`,
#'     `Y`.}
#'   \item{`start`, `end`, `width`}{Integers; `width` is
#'     `end - start + 1`.}
#'   \item{`direction`}{`gain` or `loss`; `NA` for any other `Type`.}
#'   \item{`cnf`, `tcn`}{`fractionalCopyNumber`, and `CopyNumber` as an
#'     integer.}
#'   \item{`confidence`}{`Confidence`.}
#'   \item{`masked`}{`TRUE` when `Mask_overlap_fract` is 0.45 or more.}
#' }
#'
#' @param path Paths of CNV files. `NA` entries are left out, so the `cnv`
#'   column of [ogm_exports()] can be passed as it is.
#' @param raw Output of `read_cnv_raw()`.
#' @param build `NA`, `"GRCh37"` or `"GRCh38"`: the build of the files that
#'   state none. A value that differs from the build a file states is an
#'   error.
#' @return A tibble with one row per segment; zero rows for a file without
#'   segments.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' cnv <- read_cnv(ex$cnv[1], build = ex$build[1])
#' dplyr::count(cnv, chrom, direction)
#' @export
read_cnv <- function(path, build = NA) {
  build <- check_build(build)
  tidy_cnv(read_cnv_raw(path), build)
}

#' @rdname read_cnv
#' @export
read_cnv_raw <- function(path) read_raw(path, "cnv")

#' @rdname read_cnv
#' @export
tidy_cnv <- function(raw, build = NA) finish(tidy_cnv_notes(raw, build))

# tidy_cnv() as list(table, notes); see messages.R.
tidy_cnv_notes <- function(raw, build = NA) {
  build <- check_build(build)
  builds <- check_raw(raw, "cnv", \(file, rows) {
    stated <- stated_build(file, rows)
    if (!is.na(stated) && !is.na(build) && stated != build) {
      stop_text("{file}: the build argument is {build} and the file states {stated}")
    }
    below <- round_half_up(rows$End) < round_half_up(rows$Start)
    if (any(below, na.rm = TRUE)) {
      id <- as.double(rows$Id[which(below)])
      stop_text("{file}: {length(id)} row(s) with End below Start: Id {msg_list(id)}")
    }
    coalesce(stated, build)
  })
  table <- tibble(
    file = raw$file,
    cnv_id = as.integer(raw$Id),
    build = builds,
    chrom = tidy_chrom(raw$Chromosome),
    # SPEC: S4 turns negative positions into NA with WRN-15, which only
    # tidy_smap() raises. C1 takes only the rounding of S4, so a negative
    # value is kept here.
    start = round_half_up(raw$Start),
    end = round_half_up(raw$End),
    width = .data$end - .data$start + 1L,
    direction = tidy_direction(raw$Type),
    cnf = raw$fractionalCopyNumber,
    tcn = round_half_up(raw$CopyNumber),
    confidence = raw$Confidence,
    masked = raw_column(raw, "Mask_overlap_fract", NA_real_) >= 0.45
  ) |>
    add_standard(raw, "cnv")
  notes <- bind_rows(
    chrom_notes(raw$file, list(raw$Chromosome)),
    direction_notes(raw$file, raw$Type, "Type")
  )
  list(table = table, notes = sort_notes(notes, unique(raw$file)))
}

#' Merge neighboring copy number segments
#'
#' Segments of one group, build, chromosome and direction become one
#' segment when at most `gap` bases lie between them that neither covers.
#' Overlapping, nested and adjacent segments always merge.
#'
#' With a `gap` longer than a segment of the other direction, the function
#' merges across that segment.
#'
#' @param cnv Segments from [read_cnv()] or [ogm_segments()]. `chrom`,
#'   `start`, `end`, `direction` and `build` must not be missing in any
#'   row.
#' @param gap Highest number of uncovered bases between two segments that
#'   are merged.
#' @param by Columns that define a group (tidy-select). The default is
#'   `file`. They must not hold `NA`.
#' @return A tibble with the `by` columns, `build`, `chrom`, `start`,
#'   `end`, `direction`, `n_segments` (number of segments merged), and
#'   `cnf_min` and `cnf_max` (lowest and highest `cnf` among them).
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' segments <- ogm_segments(ex)
#' cnv_merge(dplyr::filter(segments, source == "cnv"))
#' cnv_merge(dplyr::filter(segments, source == "cnv"), gap = 3e7)
#' @export
cnv_merge <- function(cnv, gap = 5e5, by = file) {
  if (!(is.numeric(gap) && length(gap) == 1 && is.finite(gap) && gap >= 0)) {
    stop_text("gap must be one number, 0 or more")
  }
  cnv <- ungroup(cnv)
  by <- names(tidyselect::eval_select(rlang::enquo(by), cnv, allow_rename = FALSE))
  own <- intersect(by, c("build", "chrom", "direction", "start", "end",
                         "n_segments", "cnf_min", "cnf_max"))
  if (length(own) > 0) stop_text("cnv_merge(): by must not select {msg_list(own)}")
  for (column in c("chrom", "start", "end", "direction", "build")) {
    rows <- which(is.na(cnv[[column]]))
    if (length(rows) > 0) {
      stop_text("cnv_merge(): {length(rows)} row(s) without {column} (rows {msg_list(rows)})")
    }
  }
  for (column in by) {
    if (anyNA(cnv[[column]])) stop_text("cnv_merge(): grouping column '{column}' holds NA")
  }
  mixed <- cnv |>
    distinct(across(all_of(c(by, "build")))) |>
    filter(n() > 1, .by = all_of(by))
  if (nrow(mixed) > 0) {
    first_group <- vctrs::vec_equal(mixed[by], mixed[1, by])
    builds <- if (length(by) == 0) mixed$build else mixed$build[first_group]
    stop_text("cnv_merge(): more than one build in one group ({msg_list(builds)})")
  }

  set <- c(by, "build", "chrom", "direction")
  cnv |>
    arrange(.data$start, .data$end) |>
    mutate(.run = merge_runs(.data$start, .data$end, gap), .by = all_of(set)) |>
    summarize(
      start = first(.data$start), end = range_na(.data$end, max), n_segments = n(),
      cnf_min = range_na(.data$cnf, min), cnf_max = range_na(.data$cnf, max),
      .by = all_of(c(set, ".run"))
    ) |>
    arrange(across(all_of(c(by, "build", "chrom", "start", "direction")))) |>
    select(all_of(c(by, "build", "chrom", "start", "end", "direction",
                    "n_segments", "cnf_min", "cnf_max")))
}

# H5. Number of the merged segment of each segment of one set, which is
# ordered by start and end. As doubles, so that `gap` can be any size.
merge_runs <- function(start, end, gap) {
  highest <- lag(cummax(as.double(end)))
  uncovered <- start - highest - 1
  cumsum(coalesce(uncovered > gap, FALSE))
}

# min() or max() of the values that are not NA; NA when there are none,
# without the warning of min() and max().
range_na <- function(x, f) {
  x <- x[!is.na(x)]
  if (length(x) == 0) vctrs::vec_init(x, 1) else f(x)
}
