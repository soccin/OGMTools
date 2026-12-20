#' List the Bionano Access exports under a folder
#'
#' One export is the set of files Access writes for one analysis job: an
#' SV file (`*_Annotated_SV.smap`), a CNV file (`*_CNV.txt` or
#' `*_Annotated_CNV.txt`) and an aneuploidy file (`*_Aneuploidy.txt`).
#' A sample folder often holds several exports (reruns, merged flowcells,
#' other pipelines, other genome builds). `ogm_exports()` returns one row
#' per export so that one can be chosen for each sample.
#'
#' Files of one export are paired by folder and export time stamp, because
#' their name prefixes do not always agree. Hidden files are skipped.
#'
#' @param path Folder to search, including its subfolders.
#' @return A tibble with one row per export:
#' \describe{
#'   \item{`dir`}{Folder that holds the files.}
#'   \item{`export`}{File name without the file type ending; taken from
#'     the SV file when there is one.}
#'   \item{`pipeline`}{`Rare Variant Analysis`, `De novo` or
#'     `Guided Assembly`, from the file name.}
#'   \item{`stamp`}{Export time from the file name.}
#'   \item{`job_id`}{Access job number, from the SV file.}
#'   \item{`build`}{Genome build, from the SV file.}
#'   \item{`smap`, `cnv`, `aneuploidy`}{Paths of the three files; `NA`
#'     when the export has no such file.}
#' }
#' @examples
#' ogm_exports(system.file("extdata", package = "OGMTools"))
#' @export
ogm_exports <- function(path) {
  files <- export_files(path)
  if (anyDuplicated(select(files, dir, stamp, kind)) > 0) {
    stop("cannot pair files: two files of one kind share a folder and time stamp", call. = FALSE)
  }
  files |>
    mutate(export = first(export, order_by = kind), .by = c(dir, stamp)) |>
    pivot_wider(names_from = kind, values_from = file, names_expand = TRUE) |>
    mutate(
      pipeline = case_when(
        str_detect(export, "De_novo") ~ "De novo",
        str_detect(export, "Guided_Assembly") ~ "Guided Assembly",
        str_detect(export, regex("Rare_?Variant", ignore_case = TRUE)) ~ "Rare Variant Analysis"
      ),
      header = map_chr(smap, \(f) if (is.na(f)) NA_character_ else read_file(f)),
      job_id = as.integer(str_extract(header, "(?<=jobs/)\\d+")),
      build = str_extract(header, "GRCh\\d+")
    ) |>
    select(dir, export, pipeline, stamp, job_id, build, smap, cnv, aneuploidy) |>
    arrange(dir, stamp)
}

# One row per export file under `path`, with what its name tells: folder,
# name without the file type ending, export time and kind of file.
export_files <- function(path) {
  tibble(file = as.character(dir_ls(path, recurse = TRUE, type = c("file", "symlink"), regexp = EXPORT_SUFFIX))) |>
    mutate(
      dir = path_dir(file),
      export = str_remove(path_file(file), EXPORT_SUFFIX),
      stamp = lubridate::mdy_hms(str_extract(export, "\\d+_\\d+_\\d{4}_\\d+_\\d+_\\d+$"), quiet = TRUE),
      kind = fct(str_to_lower(str_extract(file, "smap$|CNV(?=\\.txt$)|Aneuploidy(?=\\.txt$)")),
                 c("smap", "cnv", "aneuploidy"))
    )
}
