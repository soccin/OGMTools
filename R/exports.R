#' List the Bionano Access exports under a folder
#'
#' One export is the set of files Access writes for one analysis job: an SV
#' file (`*_Annotated_SV.smap`), a CNV file (`*_CNV.txt` or
#' `*_Annotated_CNV.txt`) and an aneuploidy file (`*_Aneuploidy.txt`).
#' `ogm_exports()` returns one row per export. The table is the input of
#' [ogm_events()] and [ogm_segments()]; filter it first to choose exports.
#'
#' Files are paired by folder and by the time stamp in the file name. The
#' package cannot verify a pair. Check every export with `names_agree`
#' `FALSE` against the records of the lab before you use its tables.
#'
#' A file that cannot be read does not stop the function: `problem` says
#' what is wrong. `ogm_events()` and `ogm_segments()` stop on such a row,
#' so filter it out with `filter(exports, is.na(problem))`.
#'
#' The package derives no sample name. Join a sample table on `export_name`
#' and `stamp`; the two together identify an export. Two exports with the
#' same key are an error.
#'
#' @param path One or more folders, searched with all their subfolders.
#' @return A tibble with one row per export:
#' \describe{
#'   \item{`export_name`}{File name without its ending and time stamp, from
#'     the smap, else the CNV file, else the aneuploidy file.}
#'   \item{`stamp`}{Time stamp as written in the file name.}
#'   \item{`folder`}{Folder that holds the files.}
#'   \item{`names_agree`}{Whether all files of the export have the same
#'     name before the time stamp.}
#'   \item{`class`}{`checked`, `contradicted` or `not checked`: whether the
#'     rule for translocation strands holds for this kind of smap.
#'     `unknown` for a smap version the package does not know. `NA` without
#'     a smap.}
#'   \item{`problem`}{`NA` when every file can be read, else the first
#'     error.}
#'   \item{`smap_version`, `pipeline`}{From the header of the smap.}
#'   \item{`job_id`}{Access job number, from the smap or the CNV file.}
#'   \item{`build`}{`GRCh37` or `GRCh38`, from the smap or the CNV file.}
#'   \item{`smap`, `cnv`, `aneuploidy`}{Paths of the files; `NA` when the
#'     export has no such file.}
#' }
#' @examples
#' ogm_exports(system.file("extdata", package = "OGMTools"))
#' @export
ogm_exports <- function(path) {
  if (length(path) == 0 || anyNA(path)) stop_text("path must name at least one folder")
  path <- as.character(path)
  absent <- path[!fs::dir_exists(path)]
  if (length(absent) > 0) stop_text("{absent[1]}: no such folder")

  files <- export_files(path)
  exports <- files |>
    summarize(
      across(c("folder", "stamp"), first),
      smap = first(.data$file[.data$kind == "smap"]),
      cnv = first(.data$file[.data$kind == "CNV"]),
      aneuploidy = first(.data$file[.data$kind == "aneuploidy"]),
      # `files` is ordered by kind: smap, CNV, aneuploidy
      export_name = first(.data$name),
      names_agree = n_distinct(.data$name) == 1,
      .by = "export"
    ) |>
    sort_exports()
  check_keys(exports)

  found <- map_plain(seq_len(nrow(exports)), \(i) {
    inspect_export(exports$smap[i], exports$cnv[i], exports$aneuploidy[i])
  })
  exports <- bind_cols(exports, list_rbind(found, ptype = EXPORT_FACTS))
  give_warnings(export_notes(files, exports))
  select(exports, all_of(EXPORT_COLS))
}

EXPORT_COLS <- c(
  "export_name", "stamp", "folder", "names_agree", "class", "problem",
  "smap_version", "pipeline", "job_id", "build", "smap", "cnv", "aneuploidy"
)

# The columns inspect_export() returns.
EXPORT_FACTS <- tibble::tibble(
  class = character(), problem = character(), smap_version = character(),
  pipeline = character(), job_id = character(), build = character()
)

# The kind of a file by the end of its name. `_Annotated_CNV.txt` comes
# before `_CNV.txt`, so that the longer one is removed from the name.
SUFFIX <- "(_Annotated_SV\\.smap|_Annotated_CNV\\.txt|_CNV\\.txt|_Aneuploidy\\.txt)$"
STAMP <- "_\\d{1,2}_\\d{1,2}_\\d{4}_\\d{1,2}_\\d{1,2}_\\d{1,2}$"
KIND_LABELS <- c("smap", "CNV", "aneuploidy")

# One row per file below `path`, with `export`, the export it belongs to
# (E1, H6), and `alone`, why it is an export of its own, if it is.
export_files <- function(path) {
  tibble(file = list_c(map(path, find_files), ptype = character())) |>
    mutate(
      folder = as.character(fs::path_dir(.data$file)),
      base = as.character(fs::path_file(.data$file)),
      place = str_c(fs::path_real(.data$folder), "/", .data$base)
    ) |>
    # a file found through two entries of `path` counts once
    filter(!duplicated(.data$place)) |>
    mutate(
      stem = str_remove(.data$base, SUFFIX),
      stamp = str_extract(.data$stem, STAMP),
      name = str_remove(.data$stem, STAMP),
      kind = case_when(
        str_ends(.data$base, "\\.smap") ~ "smap",
        str_ends(.data$base, "_CNV\\.txt") ~ "CNV",
        .default = "aneuploidy"
      )
    ) |>
    mutate(n = n(), .by = c("folder", "stamp", "kind")) |>
    mutate(
      alone = case_when(
        is.na(.data$stamp) ~ "no stamp",
        .data$n > 1 ~ "conflict"
      ),
      export = if_else(is.na(.data$alone), str_c(.data$folder, "/", .data$stamp), .data$file)
    ) |>
    arrange(match(.data$kind, KIND_LABELS), .data$file)
}

# Files with one of the four endings. A link to a file counts, also when
# the file is gone; a link to a folder does not and is not followed.
find_files <- function(path) {
  found <- fs::dir_ls(path, all = TRUE, recurse = TRUE, type = c("file", "symlink"))
  base <- fs::path_file(found)
  found <- found[str_detect(base, SUFFIX) & !str_starts(base, fixed("._"))]
  as.character(found[!fs::is_dir(found, follow = TRUE)])
}

# Order of 8.6. arrange() compares text in the C locale.
sort_exports <- function(exports) {
  arrange(exports, .data$export_name, .data$stamp, .data$folder)
}

# E6. The key must be unique (ERR-21).
check_keys <- function(exports) {
  key <- exports[c("export_name", "stamp")]
  twice <- which(duplicated(key))
  if (length(twice) == 0) return(invisible())
  same <- which(vctrs::vec_equal(key, key[twice[1], ], na_equal = TRUE))
  one <- exports[same[1], ]
  two <- exports[same[2], ]
  names_of <- \(row) {
    files <- c(row$smap, row$cnv, row$aneuploidy)
    msg_list(fs::path_file(files[!is.na(files)]))
  }
  stamp <- one$stamp
  stop_text(str_c(
    "two exports have the same export_name '{one$export_name}' and stamp ",
    "'{stamp}': '{one$folder}' ({names_of(one)}) and '{two$folder}' ",
    "({names_of(two)}). Move the files into one folder or use a narrower ",
    "path. See SPEC section 7, E6."
  ))
}

# What the files of one export say (E2). Reads every file and keeps the
# first error in place of stopping.
inspect_export <- function(smap, cnv, aneuploidy) {
  sv <- try_read(smap, \(file) tidy_smap_notes(read_smap_raw(file)))
  seg <- try_read(cnv, \(file) tidy_cnv_notes(read_cnv_raw(file)))
  whole <- try_read(aneuploidy, \(file) tidy_aneuploidy_notes(read_aneuploidy_raw(file)))
  problem <- first(c(sv$problem, seg$problem, whole$problem), na_rm = TRUE)

  values <- smap_values(header_of(smap))
  cnv_job <- first(str_match(header_of(cnv), "/jobs/([0-9]+)")[, 2], na_rm = TRUE)
  sv_build <- first(sv$table$build)
  cnv_build <- first(seg$table$build)
  if (is.na(problem) && isTRUE(sv_build != cnv_build)) {
    problem <- str_glue("the smap states {sv_build} and the CNV file states {cnv_build}")
  }
  if (is.na(problem) && isTRUE(values$job != cnv_job)) {
    problem <- str_glue("the smap names job {values$job} and the CNV file names job {cnv_job}")
  }
  tibble(
    class = if (is.na(smap)) NA_character_ else smap_class(values$version, values$pipeline),
    problem = as.character(problem),
    smap_version = values$version,
    pipeline = values$pipeline,
    job_id = coalesce(values$job, cnv_job),
    build = if (is.na(problem)) coalesce(sv_build, cnv_build) else NA_character_
  )
}

# The table of a file, or the text of the error that stopped its reader.
# Warnings are given when the output tables are built (E2).
try_read <- function(file, reader) {
  none <- tibble(build = NA_character_)
  if (is.na(file)) return(list(table = none, problem = NA_character_))
  tryCatch(
    list(table = suppressWarnings(reader(file))$table, problem = NA_character_),
    error = \(e) list(table = none, problem = conditionMessage(e))
  )
}

# Header lines of a file, also of one its reader stops on.
header_of <- function(file) {
  if (is.na(file)) return(character())
  tryCatch(header_lines(file_lines(file)), error = \(e) character())
}

# WRN-11 to WRN-14, by ID and then by the order of the exports.
# SPEC: section 12 does not say whether `<files>` are paths or names. Texts
# that name the folder (ERR-21, WRN-12) list names, WRN-11 lists paths.
export_notes <- function(files, exports) {
  files <- files |>
    mutate(place = match(.data$export, exports$export)) |>
    arrange(.data$place)
  named <- files |>
    filter(n_distinct(.data$name) > 1, .by = "export") |>
    summarize(files = msg_list(.data$file), .by = "place") |>
    mutate(name = exports$export_name[.data$place])
  conflict <- files |>
    filter(.data$alone == "conflict") |>
    summarize(files = msg_list(.data$base), .by = c("folder", "stamp", "kind"))
  unstamped <- filter(files, .data$alone == "no stamp")
  n <- sum(!is.na(exports$problem))
  text <- c(
    str_glue_data(named, "files of one export differ in name, export_name is '{name}': {files}"),
    str_glue_data(conflict, "'{folder}' holds more than one {kind} file with stamp '{stamp}', ",
                  "each of them is its own export: {files}"),
    if (n > 0) str_glue("{n} export(s) cannot be read; see the columns class and problem"),
    str_glue_data(unstamped, "{file}: no time stamp in the file name, the file is its own export")
  )
  tibble(text = as.character(text))
}
