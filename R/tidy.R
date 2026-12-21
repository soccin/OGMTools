# What the tidy functions share: chromosomes, rounding, checks of the
# table they are given, and the build. Internal.

CHROMS <- c(1:22, "X", "Y")

# S3. The numbers or texts 1 to 24 to a factor; anything else is NA.
tidy_chrom <- function(id) {
  factor(CHROMS[match(as.character(id), as.character(1:24))], levels = CHROMS)
}

# S3. TRUE for an ID that gives a warning: not 1 to 24, -1 or missing.
# SPEC: for the text `-1` in a CNV or an aneuploidy file, S3 says "any
# other text" gives the warning, and WRN-02 excepts -1. WRN-02 is followed.
odd_chrom <- function(id) !is.na(id) & !as.character(id) %in% as.character(c(-1, 1:24))

# S4. Rounds half up, unlike round(), which sends .5 to the even integer.
round_half_up <- function(x) as.integer(floor(x + 0.5))

# S4, S7. Position or size of a smap: -1 and any other negative is NA.
tidy_pos <- function(x) round_half_up(if_else(x < 0, NA, x))

odd_negative <- function(x) !is.na(x) & x < 0 & x != -1

# A raw column, or `default` in every row when the file does not have it.
raw_column <- function(raw, name, default) {
  if (name %in% names(raw)) raw[[name]] else rep(default, nrow(raw))
}

# Standard columns first, then the raw columns that are not among them.
add_standard <- function(standard, raw, kind) {
  standard |>
    select(all_of(KINDS[[kind]]$standard)) |>
    bind_cols(select(raw, -any_of(names(standard))))
}

# Checks of the table given to a tidy function (R2): required columns
# (ERR-08), then per file the class (ERR-13), the IDs (ERR-37, ERR-36) and
# `more(file, rows)`, which returns the build of the file. Returns the
# build of every row.
check_raw <- function(raw, kind, more) {
  spec <- KINDS[[kind]]
  required <- c(if (kind == "smap") ADDED_COLS else "file", spec$required)
  absent <- setdiff(required, names(raw))
  if (length(absent) > 0) {
    stop_text("the raw table lacks required column(s): {msg_list(absent)}")
  }
  files <- unique(raw$file)
  builds <- map_plain(files, \(file) {
    rows <- filter(raw, .data$file == .env$file)
    if (kind == "smap") {
      classes <- distinct(rows[c("smap_version", "pipeline")])
      for (i in seq_len(nrow(classes))) {
        check_class(file, list(version = classes$smap_version[i], pipeline = classes$pipeline[i]))
      }
    }
    for (column in spec$ids) {
      id <- rows[[column]]
      bad <- if (is.character(id)) !is_id_text(id) else !is_id(id)
      if (any(bad)) {
        stop_text("{file}: {column} holds value(s) that are not valid IDs: {msg_list(id[bad])}")
      }
    }
    check_unique(file, spec$id, rows)
    more(file, rows)
  })
  list_c(builds, ptype = character())[match(raw$file, files)]
}

# SPEC: S12, item 2 names GRCh37 for ISCN and hg19 for the link only. Item 1
# and the text of ERR-14 take the two names as one build in both columns,
# which is followed here.
BUILDS <- c(GRCh37 = "GRCh37", hg19 = "GRCh37", GRCh38 = "GRCh38", hg38 = "GRCh38")

# S12, C7b. The build that ISCN and UCSC_web_link1 of one file state. NA
# when neither column has a value.
stated_build <- function(file, rows) {
  value <- list(
    ISCN = raw_column(rows, "ISCN", NA_character_),
    UCSC_web_link1 = raw_column(rows, "UCSC_web_link1", NA_character_)
  ) |>
    map(\(x) unique(x[!is.na(x)]))
  if (all(lengths(value) == 0)) return(NA_character_)
  # The name as written, and the build it stands for.
  name <- list(
    ISCN = str_match(value$ISCN, "ogm\\[([^\\]]*)\\]")[, 2],
    UCSC_web_link1 = str_match(value$UCSC_web_link1, "db=([^&]*)")[, 2]
  )
  build <- map(name, \(x) unname(BUILDS[x]))
  for (column in names(value)) {
    bad <- value[[column]][is.na(build[[column]])]
    if (length(bad) > 0) {
      stop_text("{file}: cannot read the build: '{bad[1]}' in {column} names neither GRCh37/hg19 nor GRCh38/hg38")
    }
  }
  for (column in names(value)) {
    if (n_distinct(build[[column]]) > 1) {
      stop_text("{file}: cannot read the build: {column} names more than one build ({msg_list(name[[column]])})")
    }
  }
  empty <- names(value)[lengths(value) == 0]
  if (length(empty) > 0) stop_text("{file}: cannot read the build: {empty[1]} has no value")
  if (build$ISCN[1] != build$UCSC_web_link1[1]) {
    stop_text("{file}: cannot read the build: ISCN names {name$ISCN[1]} and UCSC_web_link1 names {name$UCSC_web_link1[1]}")
  }
  build$ISCN[1]
}

# R4c. The `build` argument as text (ERR-18).
check_build <- function(build) {
  if (!(length(build) == 1 && build %in% c(NA, "GRCh37", "GRCh38"))) {
    stop_text("build must be NA, \"GRCh37\" or \"GRCh38\"")
  }
  as.character(build)
}

# WRN-02 for the columns of `ids`, a list of vectors as long as `file`.
# The values are listed in the order of the lines, then of the columns.
chrom_notes <- function(file, ids) {
  odd <- map(ids, odd_chrom)
  note_rows(file, reduce(odd, `|`), 2, \(f, rows) {
    values <- map2(ids, odd, \(x, o) replace(x, !o, NA)[rows])
    values <- list_c(list_transpose(values))
    str_glue("{f}: chromosome ID(s) other than 1 to 24 set to NA: {msg_list(values[!is.na(values)])}")
  })
}

# C2, A2 with WRN-07.
tidy_direction <- function(type) if_else(type %in% c("gain", "loss"), type, NA)

direction_notes <- function(file, type, column) {
  note_rows(file, !type %in% c("gain", "loss"), 7, \(f, rows) {
    str_glue("{f}: {column} value(s) other than gain and loss, direction is NA: {msg_list(type[rows])}")
  })
}
