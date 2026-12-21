# SPEC sections 5 and 6, and H5.

test_that("tidy_cnv(): columns, order, types and values", {
  file <- cnv_file(
    segment("07", chrom = 23, start = "1000.5", end = 2000, Mask_overlap_fract = "0.45"),
    segment(8, chrom = "2", type = "loss", CopyNumber = 1, Mask_overlap_fract = "0.449"),
    segment(9, chrom = "-", start = "-", Mask_overlap_fract = "-")
  )
  raw <- read_cnv_raw(file)
  expect_no_warning(cnv <- tidy_cnv(raw))
  standard <- tibble(
    file = file, cnv_id = 7:9, build = NA_character_, chrom = chrom(c("X", 2, NA)),
    start = c(1001L, 1000L, NA), end = 2000L, width = c(1000L, 1001L, NA),
    direction = c("gain", "loss", "gain"), cnf = 2.9, tcn = c(3L, 1L, 3L),
    confidence = 0.999, masked = c(TRUE, FALSE, NA)
  )
  expect_identical(cnv, bind_cols(standard, select(raw, -"file")))
  expect_identical(read_cnv(cnv_file(segment(1)))$masked, NA)
})

test_that("WRN-02 and WRN-07 for a CNV file", {
  file <- cnv_file(segment(1, chrom = "chr1"), segment(2, chrom = "X", type = "gain_masked"),
                   segment(3, chrom = "-1", type = "-"))
  expect_warnings(cnv <- read_cnv(file), c(
    str_glue("{file}: chromosome ID(s) other than 1 to 24 set to NA: chr1, X"),
    str_glue("{file}: Type value(s) other than gain and loss, direction is NA: gain_masked, NA")
  ))
  expect_identical(cnv$chrom, chrom(c(NA, NA, NA)))
  expect_identical(cnv$direction, c("gain", NA, NA))
})

test_that("ERR-38: End below Start", {
  file <- cnv_file(segment(1), segment(20, start = 5, end = 4), segment(3, start = 9, end = 1))
  expect_error_text(read_cnv(file), str_glue("{file}: 2 row(s) with End below Start: Id 20, 3"))
  expect_identical(read_cnv(cnv_file(segment(1, start = 5, end = 5)))$width, 1L)
})

test_that("C7b: the build of a CNV file", {
  stated <- \(id, iscn = "ogm[GRCh37]", link = "x?db=hg19") {
    segment(id, ISCN = iscn, UCSC_web_link1 = link)
  }
  plain <- cnv_file(segment(1))
  annotated <- cnv_file(stated(1), stated(2, "-", "-"))
  expect_identical(read_cnv(plain)$build, NA_character_)
  expect_identical(read_cnv(plain, build = "GRCh38")$build, "GRCh38")
  expect_identical(read_cnv(annotated)$build, c("GRCh37", "GRCh37"))
  expect_identical(read_cnv(annotated, build = "GRCh37")$build, c("GRCh37", "GRCh37"))
  expect_identical(read_cnv(c(plain, annotated))$build, c(NA, "GRCh37", "GRCh37"))
  # annotation columns without any value state no build
  expect_identical(read_cnv(cnv_file(stated(1, "-", "-")), build = "GRCh38")$build, "GRCh38")

  expect_error_text(read_cnv(annotated, build = "GRCh38"), str_glue(
    "{annotated}: the build argument is GRCh38 and the file states GRCh37"))
  file <- cnv_file(stated(1, iscn = "-"))
  expect_error_text(read_cnv(file), str_glue("{file}: cannot read the build: ISCN has no value"))
  file <- cnv_file(segment(1, ISCN = "ogm[GRCh37]"))
  expect_error_text(read_cnv(file),
                    str_glue("{file}: cannot read the build: UCSC_web_link1 has no value"))
  file <- cnv_file(stated(1, link = "db=hg38"))
  expect_error_text(read_cnv(file), str_glue(
    "{file}: cannot read the build: ISCN names GRCh37 and UCSC_web_link1 names hg38"))
})

test_that("ERR-18: the build argument, checked before any file is read", {
  text <- "build must be NA, \"GRCh37\" or \"GRCh38\""
  for (build in list("hg19", c("GRCh37", "GRCh38"), character(), NULL, 37)) {
    expect_error_text(read_cnv("no_such_file", build), text)
    expect_error_text(read_aneuploidy("no_such_file", build), text)
    expect_error_text(tidy_cnv(read_cnv_raw(cnv_file(segment(1))), build), text)
    expect_error_text(tidy_aneuploidy(read_aneuploidy_raw(aneu_file()), build), text)
  }
})

test_that("tidy_aneuploidy(): columns, order, types, values and warnings", {
  file <- aneu_file(c(24, "gain", "0.9", "0.99", "2.5"), c("Y", "both", "1", "NA", "-"))
  expect_warnings(whole <- read_aneuploidy(file, build = "GRCh38"), c(
    str_glue("{file}: chromosome ID(s) other than 1 to 24 set to NA: Y"),
    str_glue("{file}: types value(s) other than gain and loss, direction is NA: both")
  ))
  expect_identical(whole, tibble(
    file = file, build = "GRCh38", chrom = chrom(c("Y", NA)), direction = c("gain", NA),
    frac_chr_len = c(0.9, 1), cnf = c(2.5, NA), chr = c("24", "Y"), types = c("gain", "both"),
    fractChrLen = c(0.9, 1), score = c(0.99, NA), fractCN = c(2.5, NA)
  ))
  expect_identical(suppressWarnings(read_aneuploidy(file))$build, c(NA_character_, NA))
})

# ---- cnv_merge() -----------------------------------------------------

segs <- function(start, end, ..., cnf = 3) {
  tibble(file = "a", build = "GRCh37", chrom = chrom(1), start = as.integer(start),
         end = as.integer(end), direction = "gain", cnf = cnf) |>
    mutate(...)
}
spans <- function(x) str_c(x$start, "-", x$end)

test_that("cnv_merge(): columns, order and types", {
  cnv <- segs(c(1, 5, 100), c(10, 8, 110), cnf = c(3, 2.5, NA), sample = "s", tcn = 3L)
  expect_identical(cnv_merge(cnv, gap = 0, by = c(sample, file)), tibble(
    sample = "s", file = "a", build = "GRCh37", chrom = chrom(c(1, 1)), start = c(1L, 100L),
    end = c(10L, 110L), direction = "gain", n_segments = c(2L, 1L),
    cnf_min = c(2.5, NA), cnf_max = c(3, NA)
  ))
  none <- cnv_merge(cnv[0, ])
  expect_identical(dim(none), c(0L, 9L))
  expect_type(none$cnf_min, "double")
})

test_that("cnv_merge(): the distance of H5", {
  adjacent <- segs(c(1, 11), c(10, 20))
  one_apart <- segs(c(1, 12), c(10, 20))
  expect_identical(spans(cnv_merge(adjacent, gap = 0)), "1-20")
  expect_identical(spans(cnv_merge(one_apart, gap = 0)), c("1-10", "12-20"))
  expect_identical(spans(cnv_merge(one_apart, gap = 1)), "1-20")
  # the default: 500,000 uncovered bases join, one more does not
  expect_identical(spans(cnv_merge(segs(c(1, 500011), c(10, 500020)))), "1-500020")
  expect_identical(spans(cnv_merge(segs(c(1, 500012), c(10, 500020)))), c("1-10", "500012-500020"))
  # nested and overlapping: the highest end so far counts, not the last one
  expect_identical(spans(cnv_merge(segs(c(101, 1, 20, 50), c(110, 100, 30, 105)), gap = 0)), "1-110")
  expect_identical(cnv_merge(segs(c(101, 1, 20), c(110, 100, 30)), gap = 0)$n_segments, 3L)
})

test_that("cnv_merge(): sets are kept apart", {
  two <- segs(c(1, 5, 11), c(10, 9, 20), direction = c("gain", "loss", "gain"))
  merged <- cnv_merge(two, gap = 0)
  expect_identical(spans(merged), c("1-20", "5-9"))
  expect_identical(merged$direction, c("gain", "loss"))
  # the highest end starts again with each group
  groups <- segs(c(1, 5, 50), c(100, 10, 60), file = c("b", "a", "a"))
  merged <- cnv_merge(groups, gap = 0)
  expect_identical(merged$file, c("a", "a", "b"))
  expect_identical(spans(merged), c("5-10", "50-60", "1-100"))
  # other chromosome; order by chromosome, not by its text
  chroms <- segs(c(1, 1), c(10, 10), chrom = chrom(c(10, 2)))
  expect_identical(cnv_merge(chroms)$chrom, chrom(c(2, 10)))
  # two builds in two groups
  builds <- segs(c(1, 1), c(10, 10), file = c("a", "b"), build = c("GRCh37", "GRCh38"))
  expect_identical(cnv_merge(builds)$build, c("GRCh37", "GRCh38"))
  # no grouping column
  expect_identical(names(cnv_merge(two, by = c()))[1], "build")
})

test_that("ERR-26, ERR-39: arguments of cnv_merge()", {
  cnv <- segs(1, 10)
  for (gap in list(-1, NA_real_, "1", c(1, 2), Inf, NULL)) {
    expect_error_text(cnv_merge(cnv, gap = gap), "gap must be one number, 0 or more")
  }
  expect_error_text(cnv_merge(cnv, by = c(file, chrom)), "cnv_merge(): by must not select chrom")
  expect_error_text(cnv_merge(mutate(cnv, n_segments = 1), by = c(direction, n_segments)),
                    "cnv_merge(): by must not select direction, n_segments")
})

test_that("ERR-27 to ERR-29: rows cnv_merge() cannot place", {
  cnv <- segs(c(1, 5, 9), c(10, 20, 30))
  expect_error_text(cnv_merge(mutate(cnv, build = NA_character_)),
                    "cnv_merge(): 3 row(s) without build (rows 1, 2, 3)")
  for (column in c("chrom", "start", "end", "direction")) {
    bad <- cnv
    bad[[column]][2] <- NA
    expect_error_text(cnv_merge(bad), str_glue("cnv_merge(): 1 row(s) without {column} (rows 2)"))
  }
  expect_error_text(cnv_merge(mutate(cnv, s = c("x", NA, "y")), by = s),
                    "cnv_merge(): grouping column 's' holds NA")
  mixed <- mutate(cnv, build = c("GRCh38", "GRCh37", "GRCh37"))
  text <- "cnv_merge(): more than one build in one group (GRCh38, GRCh37)"
  expect_error_text(cnv_merge(mixed), text)
  expect_error_text(cnv_merge(mixed, by = c()), text)
})
