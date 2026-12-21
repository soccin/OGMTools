# R1 and R6: reading, and the errors of the raw readers. Message IDs are
# those of SPEC section 12.

test_that("the package exports the 13 functions of R4b", {
  expect_setequal(getNamespaceExports("OGMTools"), c(
    "read_smap_raw", "read_cnv_raw", "read_aneuploidy_raw",
    "tidy_smap", "tidy_cnv", "tidy_aneuploidy",
    "read_smap", "read_cnv", "read_aneuploidy",
    "ogm_exports", "ogm_events", "ogm_segments", "cnv_merge"
  ))
})

test_that("a smap is returned as written", {
  file <- smap_file(sv_row(1, Confidence = -1), sv_row(2, SVsize = "", Orientation = "-"))
  raw <- read_smap_raw(file)
  expect_identical(names(raw), c("file", "smap_version", "pipeline", names(SMAP_COLS)))
  expect_columns(raw, tibble(
    file = file, smap_version = "0.91", pipeline = "de novo", SmapEntryID = c(1, 2),
    RefStartPos = 1000, Confidence = c(-1, 0.9), LinkID = -1, SVsize = c(500, NA),
    Orientation = NA_character_, ISCN = "ogm[GRCh37]"
  ))
})

test_that("CNV and aneuploidy files are returned as written", {
  file <- cnv_file(segment("07", Width = "1001", New = "x", VAF = "-"),
                   segment(8, Width = "", New = "NA", VAF = "0.5"))
  raw <- read_cnv_raw(file)
  expect_columns(raw, tibble(
    file = file, Id = c("07", "8"), Chromosome = "1", Start = 1000,
    Width = c(1001, NA), New = c("x", NA), VAF = c(NA, 0.5)
  ))
  file <- aneu_file(c("X", "gain", "1", "-1", "NA"))
  expect_identical(read_aneuploidy_raw(file), tibble(
    file = file, chr = "X", types = "gain", fractChrLen = 1, score = -1, fractCN = NA_real_
  ))
})

test_that("a file with a header and no data line gives zero rows", {
  smap <- read_smap_raw(smap_file())
  expect_identical(dim(smap), c(0L, 16L))
  expect_type(smap$RefStartPos, "double")
  expect_identical(dim(read_cnv_raw(cnv_file())), c(0L, 9L))
  expect_identical(dim(read_aneuploidy_raw(aneu_file())), c(0L, 6L))
  # and the tidy functions give no warning, also not WRN-01
  expect_no_warning(sv <- read_smap(smap_file(version = "0.9")))
  expect_identical(nrow(sv), 0L)
  expect_identical(nrow(read_cnv(cnv_file())), 0L)
  expect_identical(nrow(read_aneuploidy(aneu_file())), 0L)
})

test_that("carriage returns and empty lines are left out, a # in data is data", {
  lines <- smap_lines(sv_row(1), sv_row(2, Type = "#x"))
  file <- write_file(c(lines[1:5], "", str_c(lines[6], "\r"), "", lines[7]), smap_name())
  raw <- read_smap_raw(file)
  expect_identical(raw$SmapEntryID, c(1, 2))
  expect_identical(raw$UCSC_web_link1, c("x?db=hg19", "x?db=hg19"))
  expect_identical(raw$Type, c("deletion", "#x"))
  # after the first data line, a line that starts with # is a data line
  file <- write_file(c(lines, "# note"), smap_name())
  expect_error_text(read_smap_raw(file),
                    str_glue("{file}: line 8 has 1 fields and the column line has 13"))
})

test_that("several files are read together", {
  a <- smap_file(sv_row(1))
  b <- smap_file(sv_row(1, VAF = "0.5"), extra = c(VAF = "float"), version = "0.92")
  raw <- read_smap_raw(c(b, NA, a))
  expect_columns(raw, tibble(file = c(b, a), smap_version = c("0.92", "0.91"),
                             SmapEntryID = 1, VAF = c(0.5, NA)))
  # columns: those of the first file, then the ones later files add
  expect_identical(names(read_smap_raw(c(a, b))), c(names(read_smap_raw(a)), "VAF"))
})

test_that("ERR-01, ERR-31, ERR-30: errors before a file is read", {
  for (read in list(read_smap, read_cnv, read_aneuploidy)) {
    expect_error_text(read(character()), "no files to read")
    expect_error_text(read(NA), "no files to read")
    expect_error_text(read(c("a", "b", "a")), "a: named more than once in path")
    expect_error_text(read("no_such_file"), "no_such_file: cannot open the file")
  }
  dir <- temp_dir()
  expect_error_text(read_smap(dir), str_glue("{dir}: cannot open the file"))
})

test_that("ERR-02, ERR-32, ERR-03: missing and repeated header lines", {
  lines <- smap_lines(sv_row(1))
  file <- write_file(lines[-4], "a")
  expect_error_text(read_smap(file), str_glue(
    "{file}: no column line found (a header line that starts with '#h ')"))
  file <- write_file(lines[c(1:5, 4, 6)], "a")
  expect_error_text(read_smap(file), str_glue("{file}: line 6: more than one '#h ' line"))
  file <- write_file(lines[-5], "a")
  expect_error_text(read_smap(file), str_glue("{file}: no '#f' line found"))
  file <- write_file(lines[c(1:5, 5, 6)], "a")
  expect_error_text(read_smap(file), str_glue("{file}: line 6: more than one '#f ' line"))

  file <- write_file(c(cnv_lines(segment(1))[2:1], "x"), "a")
  expect_error_text(read_cnv(file), str_glue(
    "{file}: no column line found (a header line that starts with '#Id')"))
  file <- write_file("", "a")
  expect_error_text(read_aneuploidy(file), str_glue(
    "{file}: no column line found (a header line that starts with '#chr')"))
})

test_that("ERR-04, ERR-05: the type line", {
  lines <- smap_lines(sv_row(1))
  file <- write_file(replace(lines, 5, str_c(lines[5], "\tint")), "a")
  expect_error_text(read_smap(file), str_glue(
    "{file}: the '#f' line has 14 entries and the '#h' line has 13 columns"))
  file <- smap_file(sv_row(1, New = 1), extra = c(New = "double"))
  expect_error_text(read_smap(file), str_glue(
    "{file}: line 5: unknown column type 'double' in the '#f' line"))
})

test_that("ERR-06, ERR-33, ERR-07, ERR-34: column names and declared types", {
  twice <- write_file(str_replace(smap_lines(sv_row(1)), "ISCN", "Type"), "a")
  expect_error_text(read_smap(twice),
                    str_glue("{twice}: line 4: column name 'Type' occurs more than once"))
  file <- write_file(c("#Id\tId", "1\t1"), "a")
  expect_error_text(read_cnv(file),
                    str_glue("{file}: line 1: column name 'Id' occurs more than once"))

  for (name in c("file", "pos1", "poor_support")) {
    file <- smap_file(sv_row(1), extra = set_names("string", name))
    expect_error_text(read_smap(file),
                      str_glue("{file}: line 4: column name '{name}' is used by OGMTools"))
  }
  file <- cnv_file(c(segment(1), pipeline = "x"))
  expect_error_text(read_cnv(file),
                    str_glue("{file}: line 2: column name 'pipeline' is used by OGMTools"))
  file <- write_file(c("#chr\ttypes\tfractChrLen\tscore\tfractCN\tcnf", "1\tgain\t1\t1\t3\t3"), "a")
  expect_error_text(read_aneuploidy(file),
                    str_glue("{file}: line 1: column name 'cnf' is used by OGMTools"))

  file <- smap_file(sv_row(1), drop = c("ISCN", "LinkID"))
  expect_error_text(read_smap(file), str_glue("{file}: required column(s) missing: LinkID, ISCN"))
  file <- write_file("#Id\tType", "a")
  expect_error_text(read_cnv(file), str_glue(
    "{file}: required column(s) missing: Chromosome, Start, End, fractionalCopyNumber, CopyNumber, ..."))
  file <- write_file("#chr\tx", "a")
  expect_error_text(read_aneuploidy(file), str_glue(
    "{file}: required column(s) missing: types, fractChrLen, score, fractCN"))

  retype <- \(column, type) {
    cols <- replace(SMAP_COLS, column, type)
    lines <- smap_lines(sv_row(1))
    write_file(replace(lines, 5, str_c("#f ", str_flatten(cols, "\t"))), "a")
  }
  text <- "{file}: line 5: column '{column}' has type '{type}' in the '#f' line, expected {expected}"
  cases <- tibble(
    column = c("SmapEntryID", "LinkID", "RefStartPos", "Orientation"),
    type = c("float", "string", "string", "int"),
    expected = c("int", "int", "int or float", "string")
  )
  purrr::pwalk(cases, \(column, type, expected) {
    file <- retype(column, type)
    expect_error_text(read_smap(file), str_glue(text))
  })
  expect_identical(read_smap(retype("RefStartPos", "int"))$pos1, 1000L)
})

test_that("ERR-12, ERR-13: file class", {
  own <- utils::packageVersion("OGMTools")
  for (case in list(c("0.93", "de novo"), c("0.9", "other"), c("0.91", "rvp"), c("0.90", "rvp"))) {
    file <- smap_file(sv_row(1), version = case[1], pipeline = case[2])
    text <- as.character(str_glue(
      "{file}: smap version {case[1]} (pipeline '{case[2]}') is not known to OGMTools {own}. ",
      "The package must be updated and the new version checked before this file can be read. ",
      "See SPEC section 3, R6."))
    expect_error_text(read_smap_raw(file), text)
    ex <- suppressWarnings(ogm_exports(fs::path_dir(file)))
    expect_columns(ex, tibble(class = "unknown", problem = text, smap_version = case[1],
                              pipeline = case[2], build = NA_character_))
    # the tidy function checks the pair again
    raw <- read_smap_raw(smap_file(sv_row(1)))
    raw <- mutate(raw, file = .env$file, smap_version = case[1], pipeline = case[2])
    expect_error_text(tidy_smap(raw), text)
  }
  file <- write_file(smap_lines(sv_row(1))[-1], smap_name())
  text <- as.character(str_glue(
    "{file}: the header has no '# SMAP File Version:' line. See SPEC section 3, R6."))
  expect_error_text(read_smap(file), text)
  ex <- suppressWarnings(ogm_exports(fs::path_dir(file)))
  expect_columns(ex, tibble(class = "unknown", problem = text, smap_version = NA_character_,
                            pipeline = "de novo", job_id = "41"))
  file <- write_file(smap_lines(sv_row(1))[-2], smap_name())
  text <- as.character(str_glue(
    "{file}: the header has no \"pipeline\" value in a '# VAF:' line. See SPEC section 3, R6."))
  expect_error_text(read_smap(file), text)
  ex <- suppressWarnings(ogm_exports(fs::path_dir(file)))
  expect_columns(ex, tibble(class = "unknown", problem = text, pipeline = NA_character_))
})

test_that("the known file classes are read", {
  expect_no_warning(read_smap(smap_file(sv_row(1), version = "0.91")))
  expect_no_warning(read_smap(smap_file(sv_row(1), version = "0.92")))
  expect_no_warning(read_smap(smap_file(sv_row(1), version = "0.9", pipeline = "rvp")))
  file <- smap_file(sv_row(1), version = "0.9")
  expect_warnings(read_smap(file), str_glue(
    "{file}: smap version 0.9 with pipeline 'de novo' has not been checked; ",
    "translocation strands are NA. See SPEC section 3, R6."))
})

test_that("ERR-09, ERR-10: data lines", {
  lines <- smap_lines(sv_row(1), sv_row(2))
  file <- write_file(c(lines[1:6], "", str_c(lines[7], "\t")), "a")
  # line numbers count the empty line
  expect_error_text(read_smap(file),
                    str_glue("{file}: line 8 has 14 fields and the column line has 13"))
  file <- smap_file(sv_row(1), sv_row(2, RefStartPos = "10 kb"))
  expect_error_text(read_smap(file),
                    str_glue("{file}: line 7, column 'RefStartPos': '10 kb' is not a number"))
  file <- aneu_file(c("1", "gain", "1", "high", "3"))
  expect_error_text(read_aneuploidy(file),
                    str_glue("{file}: line 3, column 'score': 'high' is not a number"))
})

test_that("the number grammar of R1", {
  good <- c("1e-3", ".5", "5.", "+2", "-1", "1.5E+3")
  file <- do.call(cnv_file, purrr::imap(good, \(x, i) segment(i, Confidence = x)))
  expect_identical(read_cnv_raw(file)$Confidence, c(0.001, 0.5, 5, 2, -1, 1500))
  for (x in c("Inf", "NaN", "0x1A", "1,000", ".", "e5", " 1", "TRUE")) {
    file <- cnv_file(segment(1, Confidence = x))
    expect_error_text(read_cnv(file),
                      str_glue("{file}: line 3, column 'Confidence': '{x}' is not a number"))
  }
})

test_that("ERR-35: IDs of a smap", {
  rule <- "is not a valid ID (a whole number from 0 to 2147483647)"
  for (column in c("SmapEntryID", "QryContigID", "RefcontigID1", "RefcontigID2", "LinkID")) {
    for (x in c("1.5", "-2", "2147483648")) {
      file <- smap_file(replace(sv_row(1), column, x))
      expect_error_text(read_smap(file), str_glue("{file}: line 6, column '{column}': '{x}' {rule}"))
    }
  }
  for (column in c("SmapEntryID", "QryContigID")) {
    for (x in c("-1", "", "-", "NA")) {
      file <- smap_file(replace(sv_row(1), column, x))
      expect_error_text(read_smap(file), str_glue("{file}: line 6, column '{column}': '{x}' {rule}"))
    }
  }
  file <- smap_file(sv_row(1, RefcontigID1 = "-", RefcontigID2 = "", LinkID = "NA"),
                    sv_row(2, RefcontigID1 = -1, SmapEntryID = "2147483647"))
  expect_no_warning(sv <- read_smap(file))
  expect_columns(sv, tibble(sv_id = c(1L, 2147483647L), chrom1 = chrom(c(NA, NA)),
                            chrom2 = chrom(c(NA, 1)), link_id = NA_integer_))
})

test_that("ERR-35: IDs of a CNV file", {
  for (x in c("1.0", "-1", "+1", "1e3", "", "NA", "a", "2147483648")) {
    file <- cnv_file(segment(x))
    expect_error_text(read_cnv(file), str_glue(
      "{file}: line 3, column 'Id': '{x}' is not a valid ID (a whole number from 0 to 2147483647)"))
  }
})

test_that("ERR-36: IDs that repeat in a file", {
  file <- smap_file(sv_row(100000), sv_row(2), sv_row(100000), sv_row(2))
  expect_error_text(read_smap(file),
                    str_glue("{file}: SmapEntryID value(s) occur more than once: 100000, 2"))
  file <- cnv_file(segment("07"), segment("7"))
  expect_error_text(read_cnv(file), str_glue("{file}: Id value(s) occur more than once: 7"))
  # the same ID in two files is allowed
  expect_identical(read_cnv(c(cnv_file(segment(1)), cnv_file(segment(1))))$cnv_id, c(1L, 1L))
  expect_identical(read_smap(c(smap_file(sv_row(1)), smap_file(sv_row(1))))$sv_id, c(1L, 1L))
})

test_that("ERR-11: a column with two types", {
  a <- smap_file(sv_row(1, New = 1), extra = c(New = "int"))
  b <- smap_file(sv_row(1, New = "x"), extra = c(New = "string"))
  text <- str_glue("column 'New' is a number in '{a}' and text in '{b}'")
  expect_error_text(read_smap(c(a, b)), text)
  expect_error_text(read_smap(c(b, a)), text)
})

test_that("a file with two errors gives the one that comes first in R1", {
  # a missing column (5) before the class (6)
  file <- smap_file(sv_row(1), drop = "ISCN", version = "9")
  expect_error_text(read_smap(file), str_glue("{file}: required column(s) missing: ISCN"))
  # a reserved name before a missing column
  file <- smap_file(sv_row(1), drop = "ISCN", extra = c(pos1 = "int"))
  expect_error_text(read_smap(file),
                    str_glue("{file}: line 4: column name 'pos1' is used by OGMTools"))
  # the class (6) before the data lines (7)
  file <- smap_file(sv_row("x"), version = "9")
  expect_match(error_text(read_smap(file)), "is not known to OGMTools")
  # an earlier line before a later one, whatever the kind of error
  lines <- smap_lines(sv_row(1, SVsize = "x"), sv_row(2))
  file <- write_file(replace(lines, 7, "2"), "a")
  expect_error_text(read_smap(file), str_glue("{file}: line 6, column 'SVsize': 'x' is not a number"))
  file <- write_file(replace(lines[c(1:5, 7, 6)], 6, "2"), "a")
  expect_error_text(read_smap(file), str_glue("{file}: line 6 has 1 fields and the column line has 13"))
  # fields from left to right
  file <- smap_file(sv_row(1, RefcontigID1 = "1.5", SVsize = "x"))
  expect_match(error_text(read_smap(file)), "'RefcontigID1': '1.5' is not a valid ID")
  # a bad field (7) before a repeated ID (8), the first file before the second
  file <- smap_file(sv_row(1), sv_row(1), sv_row(2, SVsize = "x"))
  expect_error_text(read_smap(c(file, "no_such_file")),
                    str_glue("{file}: line 8, column 'SVsize': 'x' is not a number"))
})

test_that("a list in a message holds each entry once and at most 5", {
  expect_identical(msg_list(c(1, 2, 2, 1e5, NA, 0.5)), "1, 2, 100000, NA, 0.5")
  expect_identical(msg_list(1:7), "1, 2, 3, 4, 5, ...")
  expect_identical(msg_list(c("a", NA)), "a, NA")
})
