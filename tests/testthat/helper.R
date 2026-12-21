library(dplyr, warn.conflicts = FALSE)
library(stringr)

TEST_STAMP <- "_1_2_2025_3_4_5"

# Paths of the synthetic exports in inst/extdata.
extdata <- function(...) system.file("extdata", ..., package = "OGMTools", mustWork = TRUE)

# A new empty folder inside the R session's temporary folder.
temp_dir <- function() as.character(fs::dir_create(fs::file_temp("ogmtools")))

write_file <- function(lines, name, dir = temp_dir()) {
  fs::dir_create(dir)
  path <- as.character(fs::path(dir, name))
  readr::write_lines(lines, path)
  path
}

# ---- smap files ------------------------------------------------------

SMAP_COLS <- c(
  SmapEntryID = "int", QryContigID = "int", RefcontigID1 = "int",
  RefcontigID2 = "int", RefStartPos = "float", RefEndPos = "float",
  Confidence = "float", Type = "string", LinkID = "int", SVsize = "float",
  Orientation = "string", ISCN = "string", UCSC_web_link1 = "string"
)

# One data line as a named text vector. The defaults are a deletion.
sv_row <- function(id, ..., cols = SMAP_COLS) {
  x <- c(
    SmapEntryID = id, QryContigID = 100 + suppressWarnings(as.numeric(id)),
    RefcontigID1 = 1, RefcontigID2 = 1, RefStartPos = "1000.0",
    RefEndPos = "2000.0", Confidence = "0.9", Type = "deletion", LinkID = -1,
    SVsize = "500.0", Orientation = "NA", ISCN = "ogm[GRCh37]",
    UCSC_web_link1 = "x?db=hg19"
  )
  new <- c(...)
  x[names(new)] <- new
  x
}

tra <- function(id, c1, p1, c2, p2, orientation, ...) {
  sv_row(id, RefcontigID1 = c1, RefStartPos = p1, RefcontigID2 = c2, RefEndPos = p2,
       Orientation = orientation, Type = "translocation_interchr", SVsize = -1, ...)
}

inv <- function(id, start, end, link, ..., type = "inversion") {
  sv_row(id, RefStartPos = start, RefEndPos = end, LinkID = link, Type = type, ...)
}

partial <- function(id, start, link, ...) {
  sv_row(id, RefStartPos = start, RefEndPos = -1, RefcontigID2 = -1, LinkID = link,
       Type = "inversion_partial", Confidence = -1, UCSC_web_link1 = "-", ...)
}

smap_lines <- function(..., version = "0.91", pipeline = "de novo", extra = character(),
                       job = 41, drop = character()) {
  cols <- c(SMAP_COLS, extra)
  cols <- cols[setdiff(names(cols), drop)]
  rows <- purrr::map_chr(list(...), \(x) str_flatten(x[names(cols)], "\t"))
  c(
    str_glue("# SMAP File Version:\t{version}"),
    str_glue('# VAF: {{"pipeline": "{pipeline}"}}'),
    str_glue("# Reference Maps From: /home/access/jobs/{job}/ref.cmap"),
    str_c("#h ", str_flatten(names(cols), "\t")),
    str_c("#f ", str_flatten(cols, "\t")),
    rows
  )
}

smap_name <- function(name = "S", stamp = TEST_STAMP) str_c(name, stamp, "_Annotated_SV.smap")

smap_file <- function(..., name = smap_name(), dir = temp_dir()) {
  write_file(smap_lines(...), name, dir)
}

# ---- CNV and aneuploidy files ----------------------------------------

segment <- function(id, ..., chrom = 1, start = 1000, end = 2000, type = "gain") {
  x <- c(Id = id, Chromosome = chrom, Start = start, End = end, Type = type,
         fractionalCopyNumber = "2.9", CopyNumber = 3, Confidence = "0.999")
  new <- c(...)
  x[names(new)] <- new
  x
}

cnv_lines <- function(..., header = "# CNV pipeline calls") {
  rows <- list(...)
  cols <- if (length(rows) > 0) names(rows[[1]]) else names(segment(1))
  c(header, str_c("#", str_flatten(cols, "\t")),
    purrr::map_chr(rows, \(x) str_flatten(x[cols], "\t")))
}

cnv_file <- function(..., name = str_c("S", TEST_STAMP, "_CNV.txt"), dir = temp_dir()) {
  write_file(cnv_lines(...), name, dir)
}

aneu_file <- function(..., name = str_c("S", TEST_STAMP, "_Aneuploidy.txt"), dir = temp_dir()) {
  rows <- purrr::map_chr(list(...), \(x) str_flatten(x, "\t"))
  write_file(c("# results", "#chr\ttypes\tfractChrLen\tscore\tfractCN", rows), name, dir)
}

# ---- expectations ----------------------------------------------------

# The message of the error, or the messages of all warnings, of an
# expression. Section 12 is binding word for word, so tests compare whole
# texts.
error_text <- function(expr) {
  tryCatch({
    force(expr)
    "no error"
  }, error = conditionMessage)
}

warning_texts <- function(expr) {
  texts <- character()
  withCallingHandlers(force(expr), warning = \(w) {
    texts <<- c(texts, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  texts
}

expect_error_text <- function(expr, text) expect_identical(error_text(expr), as.character(text))
expect_warnings <- function(expr, text) expect_identical(warning_texts(expr), as.character(text))

chrom <- function(x) factor(x, levels = c(1:22, "X", "Y"))

# Compare the named columns of a table with a tibble of expected values.
expect_columns <- function(table, expected) {
  expect_identical(as.list(table[names(expected)]), as.list(expected))
}
