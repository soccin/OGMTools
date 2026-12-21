#' Structural variant events of Bionano exports
#'
#' `ogm_events()` returns one row per SV event for all exports in the
#' table. Bionano writes one row for each map that shows a variant, so one
#' variant can have several rows. Calls of one file are one event when they
#' have the same `svtype`, identical positions and the same strands;
#' insertions and deletions must also be similar in size (each `svlen` at
#' least 0.8 of the next higher one). Calls at neighboring labels stay
#' separate events, so the number of events is not the number of variants.
#'
#' The function filters nothing: the three flag columns say which filters
#' of Bionano would remove the event.
#'
#' @param exports Table of [ogm_exports()], or a subset of its rows. More
#'   columns, such as those of a joined sample table, are ignored. A row
#'   with a `problem` is an error.
#' @return A tibble with one row per event, ordered by `file` and position.
#'   `event_id` is the `sv_id` of the lead call, the call with the highest
#'   confidence. `sv_ids` lists the `sv_id` of every call, `n_calls` and
#'   `n_maps` count the calls and the maps they are on. `svlen_min` and
#'   `svlen_max` give the range of `svlen`. A flag is `TRUE` when it is
#'   `TRUE` on every call. The other columns are those of [read_smap()],
#'   with the values of the lead call.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' ogm_events(ex)
#' @export
ogm_events <- function(exports) {
  exports <- exports |>
    check_exports() |>
    filter(!is.na(.data$smap))
  results <- map_plain(seq_len(nrow(exports)), \(i) {
    result <- tidy_smap_notes(read_smap_raw(exports$smap[i]))
    result$table <- result$table |>
      sv_events() |>
      mutate(export_name = exports$export_name[i], stamp = exports$stamp[i])
    result
  })
  table <- bind_rows(EVENTS, map(results, "table")) |>
    arrange(.data$file, .data$chrom1, .data$pos1, .data$chrom2, .data$pos2, .data$event_id)
  # SPEC: section 8 processes the exports by export_name; section 12 orders
  # the warnings by file as in the returned table. Errors follow the first,
  # warnings the second.
  notes <- bind_rows(tibble(file = character(), text = character()), map(results, "notes"))
  finish(list(table = table, notes = arrange(notes, .data$file)))
}

# Columns and types of the table (8.6).
EVENTS <- tibble::tibble(
  export_name = character(), stamp = character(),
  smap_version = character(), pipeline = character(), file = character(),
  event_id = integer(), sv_ids = character(),
  n_calls = integer(), n_maps = integer(),
  svtype = character(), svtype_raw = character(), build = character(),
  chrom1 = factor(levels = c(1:22, "X", "Y")), pos1 = integer(), strand1 = character(),
  chrom2 = factor(levels = c(1:22, "X", "Y")), pos2 = integer(), strand2 = character(),
  svlen = integer(), svlen_min = integer(), svlen_max = integer(),
  confidence = double(), vaf = double(), ctrl_pct = double(),
  genes = character(), fusion = character(),
  masked = logical(), low_confidence = logical(), poor_support = logical()
)

# The checks ogm_events() and ogm_segments() make on their input (R4c),
# and the order in which they process the exports.
check_exports <- function(exports) {
  absent <- setdiff(EXPORT_COLS, names(exports))
  if (length(absent) > 0) {
    stop_text("exports lacks column(s) of ogm_exports(): {msg_list(absent)}")
  }
  exports <- exports |>
    ungroup() |>
    select(all_of(EXPORT_COLS)) |>
    sort_exports()
  check_keys(exports)
  bad <- filter(exports, !is.na(.data$problem))
  if (nrow(bad) > 0) {
    stop_text(str_c(
      "export '{bad$export_name[1]}' (stamp '{bad$stamp[1]}') cannot be read: ",
      "{bad$problem[1]} Leave such rows out, for example with ",
      "filter(exports, is.na(problem))."
    ))
  }
  exports
}

# Events of the tidy table of one file (EV1, EV2).
sv_events <- function(sv) {
  sv |>
    mutate(.event = event_groups(sv)) |>
    # the lead call first
    arrange(desc(.data$confidence), .data$sv_id) |>
    summarize(
      across(c("smap_version", "pipeline", "file"), first),
      event_id = first(.data$sv_id),
      sv_ids = str_flatten(number_text(sort(.data$sv_id)), ";"),
      n_calls = n(),
      n_maps = n_distinct(.data$QryContigID),
      svlen_min = range_na(.data$svlen, min),
      svlen_max = range_na(.data$svlen, max),
      across(c("svtype", "svtype_raw", "build", "chrom1", "pos1", "strand1",
               "chrom2", "pos2", "strand2", "svlen", "confidence", "vaf",
               "ctrl_pct", "genes", "fusion"), first),
      # all() is FALSE with any FALSE, else NA with any NA, else TRUE
      across(c("masked", "low_confidence", "poor_support"), all),
      .by = ".event"
    ) |>
    select(-".event")
}

# EV1. A number for each call; calls with the same number are one event.
event_groups <- function(sv) {
  sized <- sv$svtype %in% c("INS", "DEL")
  no_strand <- is.na(sv$strand1) | is.na(sv$strand2)
  by_orientation <- sv$svtype %in% "TRA" & no_strand
  comparable <- smap_class(sv$smap_version, sv$pipeline) != "checked" &
    sv$Orientation %in% ORIENTATIONS
  single <- is.na(sv$svtype) | is.na(sv$chrom1) | is.na(sv$pos1) |
    is.na(sv$chrom2) | is.na(sv$pos2) |
    (sv$svtype %in% "INV" & no_strand) |
    (by_orientation & !comparable) |
    (sized & (is.na(sv$svlen) | sv$svlen == 0))
  tibble(
    row = seq_along(single),
    single = if_else(single, .data$row, 0L),
    svtype = sv$svtype,
    inverted = sv$svtype_raw %in% "duplication_inverted",
    chrom1 = sv$chrom1, pos1 = sv$pos1, chrom2 = sv$chrom2, pos2 = sv$pos2,
    strand1 = sv$strand1, strand2 = sv$strand2,
    orientation = if_else(by_orientation, sv$Orientation, NA),
    swapped = by_orientation & is_swapped(sv),
    # sizes in order; a new event starts below a ratio of 0.8
    svlen = if_else(sized, as.double(sv$svlen), 0),
    sv_id = sv$sv_id
  ) |>
    arrange(.data$svlen, .data$sv_id) |>
    mutate(
      step = cumsum(coalesce(5 * lag(.data$svlen) < 4 * .data$svlen, FALSE)),
      .by = !c("row", "svlen", "sv_id")
    ) |>
    mutate(group = vctrs::vec_group_id(pick(!c("row", "svlen", "sv_id")))) |>
    arrange(.data$row) |>
    pull("group") |>
    as.integer()
}
