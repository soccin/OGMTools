test_that("read_smap_raw() returns the Bionano columns as written", {
  raw <- read_smap_raw(demo1("Annotated_SV.smap"))
  expect_equal(dim(raw), c(19, 50))
  expect_equal(names(raw)[1:3], c("file", "SmapEntryID", "QryContigID"))
  expect_equal(unique(raw$file), as.character(demo1("Annotated_SV.smap")))
  expect_type(raw$SmapEntryID, "double")
  expect_type(raw$RefStartPos, "double")
  expect_type(raw$Type, "character")
  expect_type(raw$ISCN, "character")
})

test_that("read_smap_raw() reads `-` and NA as missing and keeps -1", {
  raw <- read_smap_raw(demo1("Annotated_SV.smap"))
  expect_equal(sum(!is.na(raw$PutativeGeneFusion)), 4)
  expect_equal(sum(!is.na(raw$Orientation)), 5)
  one <- filter(raw, SmapEntryID == 12)
  expect_equal(one$RefcontigID2, -1)
  expect_equal(one$RefEndPos, -1)
  expect_true(is.na(one$Algorithm))
})

test_that("read_smap_raw() binds files with different column sets", {
  raw <- read_smap_raw(c(demo1("Annotated_SV.smap"), demo2("Annotated_SV.smap")))
  expect_equal(dim(raw), c(24, 53))
  expect_equal(count(raw, file)$n, c(19, 5))
  expect_equal(count(raw, Zygosity)$n, c(2, 1, 2, 19))
})

test_that("read_smap_raw() rejects a file that is not a smap", {
  expect_error(read_smap_raw(demo1("CNV.txt")), "no column name line")
})

test_that("read_smap() is tidy_smap() of read_smap_raw()", {
  files <- c(demo1("Annotated_SV.smap"), demo2("Annotated_SV.smap"))
  expect_identical(read_smap(files), tidy_smap(read_smap_raw(files)))
})

test_that("tidy_smap() puts the standard columns first and keeps the rest", {
  sv <- read_smap(demo1("Annotated_SV.smap"))
  standard <- c("file", "sv_id", "chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2",
                "svtype", "svtype_raw", "svlen", "vaf", "confidence", "ctrl_pct", "genes",
                "fusion", "build")
  expect_equal(names(sv)[1:17], standard)
  expect_equal(dim(sv), c(19, 59))
  expect_true(all(c("RefcontigID1", "RefStartPos", "SVsize", "Orientation", "LinkID") %in% names(sv)))
  expect_false(any(c("SmapEntryID", "Type", "VAF", "Confidence", "swap", "side") %in% names(sv)))
  expect_type(sv$sv_id, "integer")
  expect_type(sv$pos1, "integer")
  expect_type(sv$svlen, "integer")
  expect_equal(levels(sv$chrom1), c(1:22, "X", "Y"))
  expect_equal(levels(sv$chrom2), c(1:22, "X", "Y"))
})

test_that("tidy_smap() maps every Bionano type", {
  sv <- read_smap(demo1("Annotated_SV.smap"))
  expect_equal(
    sv |> distinct(svtype_raw, svtype) |> arrange(svtype_raw) |> pull(svtype),
    c("DEL", "DEL", "DUP", "INV", "DUP", "INS", "INV", "INV", "INV", "TRA", "TRA")
  )
  expect_equal(count(sv, svtype)$n, c(7, 2, 1, 4, 5))
})

test_that("tidy_smap() puts the lower breakend first with its strand", {
  sv <- read_smap(demo1("Annotated_SV.smap"))
  ends <- \(id) {
    sv |>
      filter(sv_id == id) |>
      mutate(across(c(chrom1, chrom2), as.character)) |>
      select(chrom1, pos1, strand1, chrom2, pos2, strand2) |>
      as.list()
  }
  expect_equal(ends(15), list(chrom1 = "9", pos1 = 130000000L, strand1 = "+",
                              chrom2 = "22", pos2 = 23000000L, strand2 = "-"))
  # written as 14 -> 11
  expect_equal(ends(16), list(chrom1 = "11", pos1 = 69000000L, strand1 = "+",
                              chrom2 = "14", pos2 = 100000000L, strand2 = "-"))
  # written as 60 Mb -> 20 Mb on one chromosome
  expect_equal(ends(18), list(chrom1 = "12", pos1 = 20000000L, strand1 = "-",
                              chrom2 = "12", pos2 = 60000000L, strand2 = "+"))
  expect_equal(ends(19), list(chrom1 = "X", pos1 = 70000000L, strand1 = "-",
                              chrom2 = "Y", pos2 = 15000000L, strand2 = "-"))
  two <- filter(sv, !is.na(chrom2))
  expect_true(all(as.integer(two$chrom1) <= as.integer(two$chrom2)))
  expect_true(all(two$pos1 <= two$pos2 | two$chrom1 != two$chrom2))
})

test_that("tidy_smap() handles calls with one breakpoint", {
  one <- read_smap(demo1("Annotated_SV.smap")) |> filter(sv_id == 12)
  expect_equal(as.character(one$chrom1), "6")
  expect_equal(one$pos1, 31000000L)
  expect_true(is.na(one$chrom2))
  expect_true(is.na(one$pos2))
  expect_true(is.na(one$strand1))
  expect_equal(one$svtype, "INV")
  expect_equal(one$svlen, 1000000L)
  expect_true(is.na(one$ctrl_pct))
})

test_that("tidy_smap() sets svlen and build", {
  sv <- read_smap(c(demo1("Annotated_SV.smap"), demo2("Annotated_SV.smap")))
  expect_true(all(is.na(filter(sv, svtype == "TRA")$svlen)))
  expect_false(anyNA(filter(sv, svtype != "TRA")$svlen))
  expect_equal(filter(sv, sv_id == 4, build == "GRCh37")$svlen, 955001L)
  expect_equal(count(sv, build)$n, c(19, 5))
  expect_equal(count(sv, build)$build, c("GRCh37", "GRCh38"))
})

test_that("a smap without calls gives zero rows", {
  dir <- temp_dir()
  empty <- fs::path(dir, "none_Annotated_SV.smap")
  readr::read_lines(demo2("Annotated_SV.smap"), n_max = 8) |> readr::write_lines(empty)
  sv <- read_smap(empty)
  expect_equal(dim(sv), c(0, 62))
  expect_s3_class(sv$chrom1, "factor")
  expect_type(sv$pos1, "integer")
})

test_that("a `#` inside a field is kept", {
  dir <- temp_dir()
  path <- fs::path(dir, "hash_Annotated_SV.smap")
  readr::read_lines(demo1("Annotated_SV.smap")) |>
    stringr::str_replace("GENED", "GENE#D") |>
    readr::write_lines(path)
  expect_equal(filter(read_smap(path), sv_id == 7)$genes, "GENE#D")
})
