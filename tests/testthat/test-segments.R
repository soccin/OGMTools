# SPEC section 8.2: ogm_segments().

# A folder with one export: a smap for the build, and the given files.
segment_export <- function(cnv = NULL, aneuploidy = NULL, build = "GRCh37", name = "S",
                           dir = temp_dir()) {
  link <- if (build == "GRCh37") "db=hg19" else "db=hg38"
  smap_file(sv_row(1, ISCN = str_glue("ogm[{build}]"), UCSC_web_link1 = link),
            name = smap_name(name), dir = dir)
  if (!is.null(cnv)) {
    do.call(cnv_file, c(cnv, list(name = str_c(name, TEST_STAMP, "_CNV.txt"), dir = dir)))
  }
  if (!is.null(aneuploidy)) {
    do.call(aneu_file, c(aneuploidy, list(name = str_c(name, TEST_STAMP, "_Aneuploidy.txt"), dir = dir)))
  }
  dir
}

test_that("columns, order and types of 8.6", {
  types <- c(
    export_name = "character", stamp = "character", file = "character", source = "character",
    seg_id = "integer", build = "character", chrom = "factor", start = "integer",
    end = "integer", width = "integer", direction = "character", cnf = "numeric",
    tcn = "integer", confidence = "numeric", score = "numeric", frac_chr_len = "numeric",
    masked = "logical"
  )
  seg <- ogm_segments(ogm_exports(extdata()))
  expect_identical(purrr::map_chr(seg, class), types)
  only_smap <- ogm_exports(segment_export())
  expect_identical(purrr::map_chr(ogm_segments(only_smap), class), types)
  expect_identical(nrow(ogm_segments(only_smap)), 0L)
})

test_that("CNV and aneuploidy rows, and their order", {
  dir <- segment_export(
    cnv = list(segment(5, chrom = 10, Mask_overlap_fract = "0.5"),
               segment(3, chrom = 2, start = 9000, end = 9999, Mask_overlap_fract = "0"),
               segment(4, chrom = 2, type = "loss", Mask_overlap_fract = "0")),
    aneuploidy = list(c(23, "loss", "0.9", 1, "1.1"), c(3, "gain", 1, 1, 3))
  )
  segment_export(cnv = list(segment(1)), build = "GRCh38", name = "R", dir = fs::path(dir, "r"))
  expect_no_warning(seg <- ogm_segments(ogm_exports(dir)))
  expect_columns(seg, tibble(
    export_name = c("R", "S", "S", "S", "S", "S"),
    source = c("cnv", "cnv", "cnv", "cnv", "aneuploidy", "aneuploidy"),
    seg_id = c(1L, 4L, 3L, 5L, NA, NA),
    build = c("GRCh38", rep("GRCh37", 5)),
    chrom = chrom(c(1, 2, 2, 10, 3, "X")),
    start = c(1000L, 1000L, 9000L, 1000L, 1L, 1L),
    end = c(2000L, 2000L, 9999L, 2000L, 198022430L, 155270560L),
    masked = c(NA, FALSE, FALSE, TRUE, NA, NA)
  ))
  expect_identical(seg$width, seg$end - seg$start + 1L)
})

test_that("an unknown raw column does not reach the table", {
  dir <- segment_export(cnv = list(segment(1, score = 7, frac_chr_len = "x", seg_id = 9, source = "y")))
  expect_columns(ogm_segments(ogm_exports(dir)),
                 tibble(source = "cnv", seg_id = 1L, score = NA_real_, frac_chr_len = NA_real_))
})

test_that("Appendix A: the chromosome lengths of both builds", {
  lengths <- tribble(
    ~chrom, ~GRCh37, ~GRCh38,
    "1", 249250621, 248956422,
    "2", 243199373, 242193529,
    "3", 198022430, 198295559,
    "4", 191154276, 190214555,
    "5", 180915260, 181538259,
    "6", 171115067, 170805979,
    "7", 159138663, 159345973,
    "8", 146364022, 145138636,
    "9", 141213431, 138394717,
    "10", 135534747, 133797422,
    "11", 135006516, 135086622,
    "12", 133851895, 133275309,
    "13", 115169878, 114364328,
    "14", 107349540, 107043718,
    "15", 102531392, 101991189,
    "16", 90354753, 90338345,
    "17", 81195210, 83257441,
    "18", 78077248, 80373285,
    "19", 59128983, 58617616,
    "20", 63025520, 64444167,
    "21", 48129895, 46709983,
    "22", 51304566, 50818468,
    "X", 155270560, 156040895,
    "Y", 59373566, 57227415
  )
  for (build in c("GRCh37", "GRCh38")) {
    dir <- segment_export(aneuploidy = purrr::map(1:24, \(i) c(i, "gain", 1, 1, 3)), build = build)
    seg <- ogm_segments(ogm_exports(dir))
    expect_identical(as.character(seg$chrom), lengths$chrom)
    expect_identical(seg$end, as.integer(lengths[[build]]))
    expect_identical(unique(seg$start), 1L)
  }
})

test_that("A8: the cutoff, with WRN-08 to WRN-10", {
  dir <- segment_export(aneuploidy = list(
    c(1, "gain", 1, "0.05", 3), c(2, "gain", 1, "0.0500001", 3), c(3, "gain", 1, "0.9499", 3),
    c(4, "gain", 1, "0.95", 3), c(5, "gain", 1, "0.99", 3), c(6, "gain", 1, "0.990001", 3),
    c(7, "gain", 1, "1.5", 3), c(8, "gain", 1, "-1", 3), c("-", "gain", 1, 1, 3),
    c("-", "gain", 1, "NA", 3), c(9, "gain", 1, "NA", 3), c("-", "gain", 1, "0.5", 3)
  ))
  ex <- ogm_exports(dir)
  range <- "{ex$aneuploidy}: aneuploidy score above 0.05 and at or below 0.99, a range no checked file holds: chromosome 2, 3, 4, 5, NA"
  expect_warnings(seg <- ogm_segments(ex), c(
    str_glue(range),
    str_glue("{ex$aneuploidy}: aneuploidy row(s) without a score left out: chromosome NA, 9"),
    str_glue("{ex$aneuploidy}: 1 aneuploidy row(s) without a chromosome left out")
  ))
  expect_identical(seg$chrom, chrom(4:7))
  expect_identical(suppressWarnings(ogm_segments(ex, min_score = 1))$chrom, chrom(7))
  expect_identical(suppressWarnings(ogm_segments(ex, min_score = 0))$chrom, chrom(1:7))
})

test_that("ERR-25: min_score", {
  ex <- ogm_exports(extdata())
  for (x in list(-0.1, 1.1, NA_real_, "1", c(0.5, 0.9), NULL, NaN)) {
    expect_error_text(ogm_segments(ex, min_score = x), "min_score must be one number from 0 to 1")
  }
})

test_that("ERR-24: an export without a build", {
  dir <- temp_dir()
  cnv_file(segment(1), dir = dir)
  ex <- ogm_exports(dir)
  expect_error_text(ogm_segments(ex), str_glue(
    "export 'S' (stamp '{TEST_STAMP}') has a CNV or an aneuploidy file and no build. ",
    "See SPEC section 8.2, SG1."))
  expect_identical(nrow(ogm_events(ex)), 0L)
})

test_that("the warnings of the readers are passed on, by file and ID", {
  dir <- segment_export(cnv = list(segment(1, type = "x")),
                        aneuploidy = list(c("Z", "gain", 1, 1, 3), c(1, "gain", 1, "0.96", 3)))
  ex <- ogm_exports(dir)
  expect_warnings(seg <- ogm_segments(ex), c(
    str_glue("{ex$cnv}: Type value(s) other than gain and loss, direction is NA: x"),
    str_glue("{ex$aneuploidy}: chromosome ID(s) other than 1 to 24 set to NA: Z"),
    str_glue("{ex$aneuploidy}: aneuploidy score above 0.05 and at or below 0.99, a range no checked file holds: chromosome 1"),
    str_glue("{ex$aneuploidy}: 1 aneuploidy row(s) without a chromosome left out")
  ))
  expect_identical(seg$direction, c(NA, "gain"))
})

test_that("the segments go straight into cnv_merge()", {
  seg <- ogm_segments(ogm_exports(extdata()))
  merged <- cnv_merge(filter(seg, source == "cnv"), by = c(export_name, stamp))
  expect_identical(sum(merged$n_segments), sum(seg$source == "cnv"))
})
