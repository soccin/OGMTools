# The acceptance set of SPEC section 10.1. The files and the expected values
# are copied from the text of the SPEC.

AC1 <- c(
  "# SMAP File Version:\t0.91",
  "# VAF: {\"pipeline\": \"de novo\"}",
  "# Reference Maps From: /home/access/jobs/41/ref.cmap",
  "#h SmapEntryID\tQryContigID\tRefcontigID1\tRefcontigID2\tRefStartPos\tRefEndPos\tConfidence\tType\tLinkID\tSVsize\tOrientation\tISCN\tUCSC_web_link1",
  "#f int\tint\tint\tint\tfloat\tfloat\tfloat\tstring\tint\tfloat\tstring\tstring\tstring",
  "1\t11\t1\t9\t1000.0\t5000.0\t0.90\ttranslocation_interchr\t-1\t-1\t+/+\togm[GRCh37]\tx?db=hg19",
  "2\t12\t9\t1\t5000.0\t1000.0\t0.80\ttranslocation_interchr\t-1\t-1\t-/-\togm[GRCh37]\tx?db=hg19",
  "3\t13\t9\t1\t5000.0\t1000.0\t0.70\ttranslocation_interchr\t-1\t-1\t+/+\togm[GRCh37]\tx?db=hg19"
)
AC1_NAME <- "AC1_1_2_2025_3_4_5_Annotated_SV.smap"
AC1_HEADER <- AC1[1:5]

AC6_CNV <- c(
  "# Job: https://access.example/jobs/77",
  "#Id\tChromosome\tStart\tEnd\tSize\tType\tfractionalCopyNumber\tCopyNumber\tConfidence\tUCSC_web_link1\tISCN",
  "1\t7\t1000000\t1999999\t1000000\tgain\t2.9\t3\t0.999\tx?db=hg38\togm[GRCh38]"
)
AC6_ANEU <- c(
  "#chr\ttypes\tfractChrLen\tscore\tfractCN",
  "1\tgain\t1\t0.05\t2.1",
  "2\tgain\t1\t0.95\t2.5",
  "3\tloss\t0.9\t0.99\t1.4",
  "4\tgain\t1\t1\t3.0",
  "5\tloss\t1\tNA\t1.5"
)

ac6_folder <- function(cnv = AC6_CNV, aneuploidy = "AC6_1_2_2025_3_4_5_Aneuploidy.txt") {
  dir <- temp_dir()
  write_file(cnv, "AC6_1_2_2025_3_4_5_Annotated_CNV.txt", dir)
  write_file(AC6_ANEU, aneuploidy, dir)
  dir
}

test_that("AC1: translocations, checked class", {
  file <- write_file(AC1, AC1_NAME)
  expect_no_warning(sv <- read_smap(file))
  expect_columns(sv, tibble(
    sv_id = 1:3, svtype = "TRA", svtype_raw = "translocation_interchr",
    build = "GRCh37",
    chrom1 = chrom(c(1, 1, 1)), pos1 = 1000L, strand1 = c("+", "+", "-"),
    chrom2 = chrom(c(9, 9, 9)), pos2 = 5000L, strand2 = c("-", "-", "+"),
    svlen = NA_integer_, confidence = c(0.90, 0.80, 0.70), link_id = NA_integer_,
    masked = FALSE, low_confidence = FALSE, poor_support = NA
  ))

  dir <- as.character(fs::path_dir(file))
  expect_no_warning(ex <- ogm_exports(dir))
  expect_identical(ex, tibble(
    export_name = "AC1", stamp = "_1_2_2025_3_4_5", folder = dir,
    names_agree = TRUE, class = "checked", problem = NA_character_,
    smap_version = "0.91", pipeline = "de novo", job_id = "41", build = "GRCh37",
    smap = file, cnv = NA_character_, aneuploidy = NA_character_
  ))

  expect_no_warning(ev <- ogm_events(ex))
  expect_identical(ev, tibble(
    export_name = "AC1", stamp = "_1_2_2025_3_4_5", smap_version = "0.91",
    pipeline = "de novo", file = file, event_id = c(1L, 3L), sv_ids = c("1;2", "3"),
    n_calls = c(2L, 1L), n_maps = c(2L, 1L), svtype = "TRA",
    svtype_raw = "translocation_interchr", build = "GRCh37",
    chrom1 = chrom(c(1, 1)), pos1 = 1000L, strand1 = c("+", "-"),
    chrom2 = chrom(c(9, 9)), pos2 = 5000L, strand2 = c("-", "+"),
    svlen = NA_integer_, svlen_min = NA_integer_, svlen_max = NA_integer_,
    confidence = c(0.90, 0.70), vaf = NA_real_, ctrl_pct = NA_real_,
    genes = NA_character_, fusion = NA_character_,
    masked = FALSE, low_confidence = FALSE, poor_support = NA
  ))
})

test_that("AC2: the same rows in a rvp file", {
  lines <- replace(AC1, 1:2, c("# SMAP File Version:\t0.9", "# VAF: {\"pipeline\": \"rvp\"}"))
  file <- write_file(lines, AC1_NAME)
  expect_no_warning(sv <- read_smap(file))
  expect_columns(sv, tibble(
    sv_id = 1:3, chrom1 = chrom(c(1, 1, 1)), pos1 = 1000L, strand1 = NA_character_,
    chrom2 = chrom(c(9, 9, 9)), pos2 = 5000L, strand2 = NA_character_
  ))
  ex <- ogm_exports(fs::path_dir(file))
  expect_identical(ex$class, "contradicted")
  expect_columns(ogm_events(ex), tibble(
    event_id = 1:3, sv_ids = c("1", "2", "3"), n_calls = 1L,
    strand1 = NA_character_, strand2 = NA_character_
  ))
})

AC3_ROWS <- c(
  "1\t11\t1\t1\t100.0\t200.0\t0.50\tinversion\t2\t50.0\tNA\togm[GRCh37]\tx?db=hg19",
  "2\t11\t1\t-1\t50.0\t-1\t-1\tinversion_partial\t1\t50.0\tNA\togm[GRCh37]\t-"
)

test_that("AC3: inversion record, mirror case", {
  file <- write_file(c(AC1_HEADER, AC3_ROWS), AC1_NAME)
  expect_no_warning(sv <- read_smap(file))
  expect_columns(sv, tibble(
    sv_id = 1L, svtype = "INV", svtype_raw = "inversion",
    chrom1 = chrom(1), pos1 = 50L, strand1 = "-",
    chrom2 = chrom(1), pos2 = 200L, strand2 = "-",
    svlen = 50L, confidence = 0.50, link_id = 2L, link_start = 50L,
    link_end = NA_integer_
  ))
  expect_columns(ogm_events(ogm_exports(fs::path_dir(file))),
                 tibble(event_id = 1L, sv_ids = "1", n_calls = 1L))
})

test_that("AC4: partial equal to an end after rounding", {
  rows <- replace(AC3_ROWS, 2, str_replace(AC3_ROWS[2], fixed("50.0"), "200.4"))
  file <- write_file(c(AC1_HEADER, rows), AC1_NAME)
  text <- str_glue("{file}: 2 inversion row(s) not in a valid record, kept with NA strands: SmapEntryID 1, 2")
  expect_warnings(sv <- read_smap(file), text)
  expect_columns(sv, tibble(
    sv_id = 1:2, svtype = "INV", svtype_raw = c("inversion", "inversion_partial"),
    chrom1 = chrom(c(1, 1)), pos1 = c(100L, 200L), strand1 = NA_character_,
    chrom2 = chrom(c(1, NA)), pos2 = c(200L, NA), strand2 = NA_character_,
    svlen = 50L, confidence = c(0.50, NA), link_id = 2:1,
    link_start = NA_integer_, link_end = NA_integer_, low_confidence = c(FALSE, NA)
  ))
  expect_warnings(ev <- ogm_events(ogm_exports(fs::path_dir(file))), text)
  expect_identical(ev$event_id, 1:2)
})

test_that("AC5: size condition", {
  size <- c("100.0", "80.0", "157.0", "125.0")
  rows <- str_glue("{1:4}\t{11:14}\t2\t2\t1000.0\t3000.0\t0.99\tdeletion\t-1\t{size}\tNA\togm[GRCh37]\tx?db=hg19")
  file <- write_file(c(AC1_HEADER, rows), AC1_NAME)
  ev <- ogm_events(ogm_exports(fs::path_dir(file)))
  expect_columns(ev, tibble(
    event_id = c(1L, 3L), sv_ids = c("1;2;4", "3"), n_calls = c(3L, 1L),
    n_maps = c(3L, 1L), svtype = "DEL", chrom1 = chrom(c(2, 2)), pos1 = 1000L,
    strand1 = NA_character_, chrom2 = chrom(c(2, 2)), pos2 = 3000L,
    strand2 = NA_character_, svlen = c(100L, 157L), svlen_min = c(80L, 157L),
    svlen_max = c(125L, 157L), confidence = 0.99
  ))
})

test_that("AC6: an export without a smap; aneuploidy cutoff", {
  dir <- ac6_folder()
  cnv <- as.character(fs::path(dir, "AC6_1_2_2025_3_4_5_Annotated_CNV.txt"))
  aneu <- as.character(fs::path(dir, "AC6_1_2_2025_3_4_5_Aneuploidy.txt"))
  expect_no_warning(ex <- ogm_exports(dir))
  expect_identical(ex, tibble(
    export_name = "AC6", stamp = "_1_2_2025_3_4_5", folder = dir, names_agree = TRUE,
    class = NA_character_, problem = NA_character_, smap_version = NA_character_,
    pipeline = NA_character_, job_id = "77", build = "GRCh38", smap = NA_character_,
    cnv = cnv, aneuploidy = aneu
  ))
  expect_identical(dim(ogm_events(ex)), c(0L, 29L))

  expect_warnings(seg <- ogm_segments(ex), c(
    str_glue("{aneu}: aneuploidy score above 0.05 and at or below 0.99, a range no checked file holds: chromosome 2, 3"),
    str_glue("{aneu}: aneuploidy row(s) without a score left out: chromosome 5")
  ))
  end <- c(1999999L, 242193529L, 198295559L, 190214555L)
  expect_identical(seg, tibble(
    export_name = "AC6", stamp = "_1_2_2025_3_4_5", file = c(cnv, aneu, aneu, aneu),
    source = c("cnv", "aneuploidy", "aneuploidy", "aneuploidy"),
    seg_id = c(1L, NA, NA, NA), build = "GRCh38", chrom = chrom(c(7, 2, 3, 4)),
    start = c(1000000L, 1L, 1L, 1L), end = end,
    width = c(1000000L, end[2:4]), direction = c("gain", "gain", "loss", "gain"),
    cnf = c(2.9, 2.5, 1.4, 3.0), tcn = c(3L, NA, NA, NA),
    confidence = c(0.999, NA, NA, NA), score = c(NA, 0.95, 0.99, 1),
    frac_chr_len = c(NA, 1, 0.9, 1), masked = NA
  ))
})

test_that("AC7: errors and warnings", {
  # SmapEntryID of the third data line changed to 1
  file <- write_file(replace(AC1, 8, str_replace(AC1[8], "^3", "1")), AC1_NAME)
  expect_error_text(read_smap(file),
                    str_glue("{file}: SmapEntryID value(s) occur more than once: 1"))

  # changed to 3.5
  file <- write_file(replace(AC1, 8, str_replace(AC1[8], "^3", "3.5")), AC1_NAME)
  expect_error_text(read_smap(file), str_glue(
    "{file}: line 8, column 'SmapEntryID': '3.5' is not a valid ID (a whole number from 0 to 2147483647)"
  ))

  # a column `build` added to the CNV file
  dir <- ac6_folder(cnv = c(AC6_CNV[1], str_c(AC6_CNV[2:3], c("\tbuild", "\tGRCh38"))))
  file <- fs::path(dir, "AC6_1_2_2025_3_4_5_Annotated_CNV.txt")
  text <- as.character(str_glue("{file}: line 2: column name 'build' is used by OGMTools"))
  expect_error_text(read_cnv(file), text)
  expect_warnings(ex <- ogm_exports(dir),
                  "1 export(s) cannot be read; see the columns class and problem")
  expect_identical(ex$problem, text)

  # a file without a time stamp
  file <- write_file(AC1, "AC1_Annotated_SV.smap")
  expect_warnings(
    ex <- ogm_exports(fs::path_dir(file)),
    str_glue("{file}: no time stamp in the file name, the file is its own export")
  )
  expect_columns(ex, tibble(export_name = "AC1", stamp = NA_character_))

  # an invalid Orientation
  file <- write_file(replace(AC1, 8, str_replace(AC1[8], fixed("+/+"), "+/x")), AC1_NAME)
  text <- str_glue("{file}: 1 translocation row(s) with a missing or invalid Orientation, strands are NA: SmapEntryID 3")
  expect_warnings(sv <- read_smap(file), text)
  expect_identical(sv$strand1, c("+", "+", NA))
  expect_identical(sv$strand2, c("-", "-", NA))
  expect_warnings(ev <- ogm_events(ogm_exports(fs::path_dir(file))), text)
  expect_identical(ev$sv_ids, c("1;2", "3"))

  # files of one export with different names
  dir <- ac6_folder(aneuploidy = "OTHER_1_2_2025_3_4_5_Aneuploidy.txt")
  files <- fs::path(dir, c("AC6_1_2_2025_3_4_5_Annotated_CNV.txt", "OTHER_1_2_2025_3_4_5_Aneuploidy.txt"))
  expect_warnings(ex <- ogm_exports(dir), str_glue(
    "files of one export differ in name, export_name is 'AC6': {files[1]}, {files[2]}"
  ))
  expect_columns(ex, tibble(export_name = "AC6", names_agree = FALSE))
})
