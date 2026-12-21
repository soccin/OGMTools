# SPEC section 4: the tidy SV table.

TIDY_SMAP <- c(
  "file", "smap_version", "pipeline", "sv_id", "svtype", "svtype_raw", "build",
  "chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2", "svlen", "confidence",
  "vaf", "ctrl_pct", "genes", "fusion", "link_id", "link_start", "link_end",
  "masked", "low_confidence", "poor_support"
)

test_that("columns, order and types of 8.6", {
  sv <- read_smap(smap_file(sv_row(1)))
  raw <- setdiff(names(SMAP_COLS), "file")
  expect_identical(names(sv), c(TIDY_SMAP, raw))
  types <- purrr::map_chr(sv[TIDY_SMAP], \(x) class(x)[1])
  expected <- set_names(rep("character", length(TIDY_SMAP)), TIDY_SMAP)
  expected[c("sv_id", "pos1", "pos2", "svlen", "link_id", "link_start", "link_end")] <- "integer"
  expected[c("chrom1", "chrom2")] <- "factor"
  expected[c("confidence", "vaf", "ctrl_pct")] <- "numeric"
  expected[c("masked", "low_confidence", "poor_support")] <- "logical"
  expect_identical(types, expected)
  expect_identical(levels(sv$chrom1), as.character(c(1:22, "X", "Y")))
})

test_that("the tidy step changes no raw column", {
  file <- smap_file(tra(1, 9, "5000.5", 1, "10", "+/+", VAF = "0.5"), sv_row(2, VAF = "-1"), extra = c(VAF = "float"))
  raw <- read_smap_raw(file)
  sv <- tidy_smap(raw)
  expect_identical(sv[names(raw)], raw)
  expect_identical(read_smap(file), sv)
})

test_that("ERR-08, ERR-36, ERR-37: a raw table that was changed", {
  file <- smap_file(sv_row(1), sv_row(2))
  raw <- read_smap_raw(file)
  expect_error_text(tidy_smap(select(raw, -"Type", -"ISCN")),
                    "the raw table lacks required column(s): Type, ISCN")
  expect_error_text(tidy_smap(mutate(raw, SmapEntryID = c(1, 1.5))),
                    str_glue("{file}: SmapEntryID holds value(s) that are not valid IDs: 1.5"))
  expect_error_text(tidy_smap(mutate(raw, QryContigID = c(NA, 1))),
                    str_glue("{file}: QryContigID holds value(s) that are not valid IDs: NA"))
  expect_error_text(tidy_smap(mutate(raw, SmapEntryID = 1)),
                    str_glue("{file}: SmapEntryID value(s) occur more than once: 1"))
  file <- cnv_file(segment(1), segment(2))
  raw <- read_cnv_raw(file)
  expect_error_text(tidy_cnv(select(raw, -"Id")), "the raw table lacks required column(s): Id")
  expect_error_text(tidy_cnv(mutate(raw, Id = c("1", NA))),
                    str_glue("{file}: Id holds value(s) that are not valid IDs: NA"))
  expect_error_text(tidy_cnv(mutate(raw, Id = "1")),
                    str_glue("{file}: Id value(s) occur more than once: 1"))
  raw <- read_aneuploidy_raw(aneu_file(c(1, "gain", 1, 1, 3)))
  expect_error_text(tidy_aneuploidy(select(raw, -"score")),
                    "the raw table lacks required column(s): score")
})

test_that("S3: chromosomes, with WRN-02", {
  file <- smap_file(sv_row(1, RefcontigID1 = 23, RefcontigID2 = 24),
                    sv_row(2, RefcontigID1 = 25, RefcontigID2 = 0),
                    sv_row(3, RefcontigID1 = 1, RefcontigID2 = 100000))
  expect_warnings(sv <- read_smap(file), str_glue(
    "{file}: chromosome ID(s) other than 1 to 24 set to NA: 25, 0, 100000"))
  expect_identical(sv$chrom1, chrom(c("X", NA, 1)))
  expect_identical(sv$chrom2, chrom(c("Y", NA, NA)))
})

test_that("S4, S7, S8: rounding half up and negative values, with WRN-15", {
  file <- smap_file(sv_row(1, RefStartPos = "2.5", RefEndPos = "3.5", SVsize = "0.5"),
                    sv_row(2, RefStartPos = "2.4999", RefEndPos = "100000000.5"),
                    sv_row(3, RefStartPos = -1, RefEndPos = "", SVsize = -1, Confidence = -1))
  expect_no_warning(sv <- read_smap(file))
  expect_columns(sv, tibble(pos1 = c(3L, 2L, NA), pos2 = c(4L, 100000001L, NA),
                            svlen = c(1L, 500L, NA), confidence = c(0.9, 0.9, NA)))

  file <- smap_file(sv_row(1, RefStartPos = -5, SVsize = -3), sv_row(2, RefStartPos = "-0.2"),
                    sv_row(3, RefEndPos = -2, Confidence = "-0.5"))
  expect_warnings(sv <- read_smap(file), c(
    str_glue("{file}: 2 negative value(s) other than -1 in RefStartPos set to NA: SmapEntryID 1, 2"),
    str_glue("{file}: 1 negative value(s) other than -1 in RefEndPos set to NA: SmapEntryID 3"),
    str_glue("{file}: 1 negative value(s) other than -1 in Confidence set to NA: SmapEntryID 3"),
    str_glue("{file}: 1 negative value(s) other than -1 in SVsize set to NA: SmapEntryID 1")
  ))
  expect_columns(sv, tibble(pos1 = c(NA, NA, 1000L), pos2 = c(2000L, 2000L, NA),
                            svlen = c(NA, 500L, 500L), confidence = c(0.9, 0.9, NA)))
})

test_that("S9 to S11: optional columns", {
  extra <- c(VAF = "float", "Present_in_%_of_BNG_control_samples" = "float",
             OverlapGenes = "string", PutativeGeneFusion = "string")
  file <- smap_file(
    sv_row(1, VAF = "0.25", "Present_in_%_of_BNG_control_samples" = "1.1",
         OverlapGenes = "A;B;A", PutativeGeneFusion = "A-B"),
    sv_row(2, VAF = "-1.0", "Present_in_%_of_BNG_control_samples" = "-1.0",
         OverlapGenes = "-", PutativeGeneFusion = "-"),
    extra = extra
  )
  expect_columns(read_smap(file), tibble(vaf = c(0.25, NA), ctrl_pct = c(1.1, NA),
                                         genes = c("A;B;A", NA), fusion = c("A-B", NA)))
  expect_columns(read_smap(smap_file(sv_row(1))),
                 tibble(vaf = NA_real_, ctrl_pct = NA_real_, genes = NA_character_,
                        fusion = NA_character_, poor_support = NA))
})

test_that("S12: the build and its errors (ERR-14 to ERR-17)", {
  link <- \(x) c(UCSC_web_link1 = x)
  file <- smap_file(sv_row(1, ISCN = "ogm[GRCh38] x[y]", link("http://x?db=hg38&position=chr1")),
                    sv_row(2, ISCN = "-", link("-")))
  expect_identical(read_smap(file)$build, c("GRCh38", "GRCh38"))

  none <- "names neither GRCh37/hg19 nor GRCh38/hg38"
  cases <- list(
    list(list(sv_row(1, ISCN = "GRCh37")), str_glue("'GRCh37' in ISCN {none}")),
    list(list(sv_row(1, ISCN = "ogm[GRCh36]")), str_glue("'ogm[GRCh36]' in ISCN {none}")),
    list(list(sv_row(1), sv_row(2, link("x?db=mm10"))), str_glue("'x?db=mm10' in UCSC_web_link1 {none}")),
    list(list(sv_row(1), sv_row(2, ISCN = "ogm[GRCh38]")), "ISCN names more than one build (GRCh37, GRCh38)"),
    list(list(sv_row(1), sv_row(2, link("db=hg38"))), "UCSC_web_link1 names more than one build (hg19, hg38)"),
    list(list(sv_row(1, link("db=hg38"))), "ISCN names GRCh37 and UCSC_web_link1 names hg38"),
    list(list(sv_row(1, ISCN = "-")), "ISCN has no value"),
    list(list(sv_row(1, link("-"))), "UCSC_web_link1 has no value")
  )
  for (case in cases) {
    file <- do.call(smap_file, case[[1]])
    expect_error_text(read_smap(file), str_glue("{file}: cannot read the build: {case[[2]]}"))
  }
  # the build is read per file
  a <- smap_file(sv_row(1))
  b <- smap_file(sv_row(1, ISCN = "ogm[GRCh38]", link("db=hg38")))
  expect_identical(read_smap(c(a, b))$build, c("GRCh37", "GRCh38"))
})

test_that("V1 to V8: svtype, with WRN-03; F1: masked", {
  types <- tribble(
    ~type, ~svtype, ~masked,
    "insertion", "INS", FALSE,
    "insertion_nbase", "INS", TRUE,
    "insertion_tiny", "INS", FALSE,
    "deletion", "DEL", FALSE,
    "deletion_nbase", "DEL", TRUE,
    "deletion_masked", "DEL", TRUE,
    "duplication", "DUP", FALSE,
    "duplication_split", "DUP", FALSE,
    "duplication_inverted", "DUP", FALSE,
    "inversion", "INV", FALSE,
    "inversion_paired", "INV", FALSE,
    "inversion_nbase", "INV", FALSE,
    "inversion_repeat", "INV", FALSE,
    "inversion_partial", "INV", FALSE,
    "translocation_interchr", "TRA", FALSE,
    "translocation_intrachr", "TRA", FALSE,
    "trans_interchr_common", "TRA", TRUE,
    "trans_intrachr_common", "TRA", TRUE,
    "trans_interchr_overlap", "TRA", FALSE,
    "trans_intrachr_overlap", "TRA", FALSE,
    "trans_interchr_segdupe", "TRA", TRUE,
    "trans_intrachr_segdupe", "TRA", TRUE,
    "end", NA, FALSE,
    "complex", NA, FALSE,
    "insertions", NA, FALSE,
    "intrachr_fusion", NA, FALSE,
    NA, NA, FALSE
  )
  rows <- purrr::imap(types$type, \(type, i) {
    sv_row(i, Type = coalesce(type, "-"), Orientation = "+/+")
  })
  file <- do.call(smap_file, rows)
  w <- warning_texts(sv <- read_smap(file))
  expect_identical(w[1], as.character(str_glue(
    "{file}: Type value(s) without a rule, svtype is NA: insertions, intrachr_fusion, NA")))
  expect_length(w, 2)
  expect_identical(sv$svtype_raw, types$type)
  expect_identical(sv$svtype, types$svtype)
  expect_identical(sv$masked, types$masked)
})

test_that("T1 to T3: the worked example", {
  sv <- read_smap(smap_file(tra(1, 9, 2470937, 1, 50919381, "+/-")))
  expect_columns(sv, tibble(chrom1 = chrom(1), pos1 = 50919381L, strand1 = "+",
                            chrom2 = chrom(9), pos2 = 2470937L, strand2 = "+"))
})

test_that("T1 to T3: every Orientation, swapped and not", {
  o <- c("+/+", "+/-", "-/+", "-/-")
  file <- smap_file(
    tra(1, 1, 10, 2, 20, o[1]), tra(2, 1, 10, 2, 20, o[2]),
    tra(3, 1, 10, 2, 20, o[3]), tra(4, 1, 10, 2, 20, o[4]),
    # the same chromosome, higher position first
    tra(5, 3, 20, 3, 10, o[1]), tra(6, 3, 20, 3, 10, o[2]),
    tra(7, 3, 20, 3, 10, o[3]), tra(8, 3, 20, 3, 10, o[4])
  )
  expect_no_warning(sv <- read_smap(file))
  expect_identical(sv$pos1, rep(10L, 8))
  expect_identical(sv$pos2, rep(20L, 8))
  # file order: first sign as it is, second sign inverted; then swapped
  expect_identical(str_c(sv$strand1, sv$strand2),
                   c("+-", "++", "--", "-+", "-+", "++", "--", "+-"))
})

test_that("T1: rows that are not swapped", {
  file <- smap_file(
    tra(1, 5, "10.4", 5, "10.2", "+/-"), # equal after rounding
    tra(2, 25, 10, 1, 20, "+/+"), # first chromosome NA
    tra(3, 5, 10, 5, -1, "+/+"), # position NA
    tra(4, 7, -1, 2, 20, "+/+"), # different chromosomes: position not needed
    sv_row(5, RefStartPos = 20, RefEndPos = 10) # not a translocation
  )
  sv <- suppressWarnings(read_smap(file))
  expect_columns(sv, tibble(
    chrom1 = chrom(c(5, NA, 5, 2, 1)), pos1 = c(10L, 10L, 10L, 20L, 20L),
    strand1 = c("+", "+", "+", "-", NA),
    chrom2 = chrom(c(5, 1, 5, 7, 1)), pos2 = c(10L, 20L, NA, NA, 10L),
    strand2 = c("+", "-", "-", "+", NA)
  ))
})

test_that("T2, T4: strands are NA outside the checked class; WRN-04 in every class", {
  rows <- list(tra(1, 1, 10, 2, 20, "+/+"), tra(2, 1, 10, 2, 20, "+"), tra(3, 1, 10, 2, 20, "NA"))
  for (case in list(c("0.91", "de novo"), c("0.9", "rvp"), c("0.9", "de novo"))) {
    file <- do.call(smap_file, c(rows, version = case[1], pipeline = case[2]))
    w <- warning_texts(sv <- read_smap(file))
    expect_identical(last(w), as.character(str_glue(
      "{file}: 2 translocation row(s) with a missing or invalid Orientation, ",
      "strands are NA: SmapEntryID 2, 3")))
    expect_length(w, if (case[1] == "0.9" && case[2] == "de novo") 2 else 1)
    known <- if (case[1] == "0.91") c("+", "-") else c(NA_character_, NA)
    expect_identical(sv$strand1, c(known[1], NA, NA))
    expect_identical(sv$strand2, c(known[2], NA, NA))
  }
  # Orientation on a row that is not a translocation is not used
  expect_identical(read_smap(smap_file(sv_row(1, Orientation = "+/+")))$strand1, NA_character_)
})

test_that("F2: low_confidence", {
  file <- smap_file(
    tra(1, 1, 10, 2, 20, "+/+", Confidence = "0.019"),
    tra(2, 1, 10, 2, 20, "+/+", Confidence = "0.02"),
    tra(3, 1, 10, 2, 20, "+/+", Confidence = -1),
    sv_row(4, Confidence = 0), sv_row(5, Confidence = -1), sv_row(6, Type = "end"),
    inv(7, 10, 20, 8, Confidence = "0.01"), partial(8, 30, 7)
  )
  expect_identical(read_smap(file)$low_confidence, c(TRUE, FALSE, NA, FALSE, NA, NA, TRUE))
})

test_that("F3: poor_support, with WRN-06", {
  extra <- c(Found_in_self_molecules = "string", Fail_assembly_chimeric_score = "string")
  cases <- tribble(
    ~a, ~b, ~flag,
    "yes", "pass", FALSE,
    "yes", "not_applicable", FALSE,
    "yes", "fail", TRUE,
    "yes", "failure", TRUE,
    "yes", "-", NA,
    "no", "pass", TRUE,
    "no", "fail", TRUE,
    "no", "-", TRUE,
    "-", "pass", NA,
    "-", "fail", TRUE,
    "-", "-", NA,
    "maybe", "pass", NA,
    "maybe", "fail", TRUE,
    "no", "odd", TRUE,
    "yes", "odd", NA
  )
  rows <- purrr::pmap(mutate(cases, id = row_number()), \(a, b, flag, id) {
    sv_row(id, Found_in_self_molecules = a, Fail_assembly_chimeric_score = b)
  })
  file <- do.call(smap_file, c(rows, list(extra = extra)))
  expect_warnings(sv <- read_smap(file), c(
    str_glue("{file}: value(s) of Found_in_self_molecules without a rule: maybe"),
    str_glue("{file}: value(s) of Fail_assembly_chimeric_score without a rule: odd")
  ))
  expect_identical(sv$poor_support, cases$flag)
  # one column absent
  file <- smap_file(sv_row(1, Found_in_self_molecules = "no"), sv_row(2, Found_in_self_molecules = "yes"),
                    extra = extra[1])
  expect_identical(read_smap(file)$poor_support, c(TRUE, NA))
  file <- smap_file(sv_row(1, Fail_assembly_chimeric_score = "fail"),
                    sv_row(2, Fail_assembly_chimeric_score = "pass"), extra = extra[2])
  expect_identical(read_smap(file)$poor_support, c(TRUE, NA))
})

test_that("warnings come by file, then by ID", {
  a <- smap_file(sv_row(1, Type = "x", RefcontigID1 = 30), version = "0.9")
  b <- smap_file(sv_row(1, Type = "y"))
  w <- warning_texts(read_smap(c(a, b)))
  expect_identical(str_starts(w, fixed(a)), c(TRUE, TRUE, TRUE, FALSE))
  expect_match(w[1], "has not been checked")
  expect_match(w[2], "chromosome ID")
  expect_match(w[3], "without a rule")
})
