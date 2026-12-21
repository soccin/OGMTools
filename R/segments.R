#' Copy number segments of Bionano exports
#'
#' `ogm_segments()` returns one row per copy number segment for all exports
#' in the table: every row of the CNV file, and one segment over the whole
#' chromosome for every aneuploidy row with a `score` of at least
#' `min_score`.
#'
#' Nothing is merged. A chromosome with an aneuploidy segment usually has
#' CNV segments of the same direction as well, so the same bases can be in
#' the table twice. Use `source` to take one of the two. [cnv_merge()]
#' merges neighboring segments.
#'
#' Every export with a CNV or an aneuploidy file needs a build. It comes
#' from the smap, or from an annotated CNV file. An export with neither is
#' an error.
#'
#' @inheritParams ogm_events
#' @param min_score Lowest aneuploidy score that gives a segment, from 0 to
#'   1. The function warns about scores above 0.05 and at or below 0.99.
#' @return A tibble with one row per segment. `source` is `cnv` or
#'   `aneuploidy`. `seg_id` is the `cnv_id` of a CNV row. `tcn`,
#'   `confidence` and `masked` are `NA` for aneuploidy rows, `score` and
#'   `frac_chr_len` for CNV rows. See [read_cnv()] and [read_aneuploidy()]
#'   for the other columns.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' ogm_segments(ex)
#' @export
ogm_segments <- function(exports, min_score = 0.95) {
  if (!(is.numeric(min_score) && length(min_score) == 1 && !is.na(min_score) &&
          min_score >= 0 && min_score <= 1)) {
    stop_text("min_score must be one number from 0 to 1")
  }
  exports <- exports |>
    check_exports() |>
    filter(!is.na(.data$cnv) | !is.na(.data$aneuploidy))
  bare <- filter(exports, is.na(.data$build))
  if (nrow(bare) > 0) {
    stop_text(str_c(
      "export '{bare$export_name[1]}' (stamp '{bare$stamp[1]}') has a CNV or an ",
      "aneuploidy file and no build. See SPEC section 8.2, SG1."
    ))
  }
  results <- map_plain(seq_len(nrow(exports)), \(i) {
    build <- exports$build[i]
    result <- list(
      cnv_segments(exports$cnv[i], build),
      aneuploidy_segments(exports$aneuploidy[i], build, min_score)
    )
    list(
      table = map(result, "table") |>
        list_rbind() |>
        mutate(export_name = exports$export_name[i], stamp = exports$stamp[i]),
      notes = list_rbind(map(result, "notes"))
    )
  })
  table <- bind_rows(SEGMENTS, map(results, "table")) |>
    arrange(.data$export_name, .data$stamp, .data$source != "cnv",
            .data$chrom, .data$start, .data$seg_id)
  # The exports are in the order of the table, so the warnings are too.
  notes <- bind_rows(tibble(text = character()), map(results, "notes"))
  finish(list(table = table, notes = notes))
}

# Columns and types of the table (8.6).
SEGMENTS <- tibble::tibble(
  export_name = character(), stamp = character(), file = character(),
  source = character(), seg_id = integer(), build = character(),
  chrom = factor(levels = c(1:22, "X", "Y")),
  start = integer(), end = integer(), width = integer(),
  direction = character(), cnf = double(), tcn = integer(),
  confidence = double(), score = double(), frac_chr_len = double(),
  masked = logical()
)

NO_SEGMENTS <- list(table = NULL, notes = NULL)

cnv_segments <- function(file, build) {
  if (is.na(file)) return(NO_SEGMENTS)
  result <- tidy_cnv_notes(read_cnv_raw(file), build)
  # Standard columns only: a raw column can have any name.
  result$table <- result$table |>
    select(all_of(KINDS$cnv$standard)) |>
    rename(seg_id = "cnv_id") |>
    mutate(source = "cnv")
  result
}

# A8, SG2: which aneuploidy rows become segments, with WRN-08 to WRN-10.
aneuploidy_segments <- function(file, build, min_score) {
  if (is.na(file)) return(NO_SEGMENTS)
  result <- tidy_aneuploidy_notes(read_aneuploidy_raw(file), build)
  whole <- select(result$table, all_of(c(KINDS$aneuploidy$standard, "score")))
  passing <- !is.na(whole$score) & whole$score >= min_score
  chroms <- \(rows) msg_list(whole$chrom[rows])
  result$notes <- bind_rows(
    result$notes,
    note_rows(whole$file, whole$score > 0.05 & whole$score <= 0.99, 8, \(f, rows) {
      str_glue("{f}: aneuploidy score above 0.05 and at or below 0.99, ",
               "a range no checked file holds: chromosome {chroms(rows)}")
    }),
    note_rows(whole$file, is.na(whole$score), 9, \(f, rows) {
      str_glue("{f}: aneuploidy row(s) without a score left out: chromosome {chroms(rows)}")
    }),
    note_rows(whole$file, passing & is.na(whole$chrom), 10, \(f, rows) {
      str_glue("{f}: {length(rows)} aneuploidy row(s) without a chromosome left out")
    })
  )
  result$table <- whole |>
    vctrs::vec_slice(passing & !is.na(whole$chrom)) |>
    mutate(
      source = "aneuploidy", start = 1L,
      end = CHROM_LENGTHS[[.env$build]][as.integer(.data$chrom)],
      width = .data$end
    )
  result
}

# Appendix A: lengths of chromosomes 1 to 22, X and Y.
CHROM_LENGTHS <- list(
  GRCh37 = c(
    249250621L, 243199373L, 198022430L, 191154276L, 180915260L, 171115067L,
    159138663L, 146364022L, 141213431L, 135534747L, 135006516L, 133851895L,
    115169878L, 107349540L, 102531392L, 90354753L, 81195210L, 78077248L,
    59128983L, 63025520L, 48129895L, 51304566L, 155270560L, 59373566L
  ),
  GRCh38 = c(
    248956422L, 242193529L, 198295559L, 190214555L, 181538259L, 170805979L,
    159345973L, 145138636L, 138394717L, 133797422L, 135086622L, 133275309L,
    114364328L, 107043718L, 101991189L, 90338345L, 83257441L, 80373285L,
    58617616L, 64444167L, 46709983L, 50818468L, 156040895L, 57227415L
  )
)
