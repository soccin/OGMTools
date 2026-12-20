test_that("ogm_exports() lists one row per export", {
  ex <- ogm_exports(extdata())
  expect_equal(
    names(ex),
    c("dir", "export", "pipeline", "stamp", "job_id", "build", "smap", "cnv", "aneuploidy")
  )
  expect_equal(nrow(ex), 2)
  expect_equal(fs::path_file(ex$dir), c("DEMO1", "DEMO2"))
  expect_equal(ex$export, c("DEMO1_-_Rare_Variant_Analysis_1_15_2030_9_5_7",
                            "DEMO2_-_Guided_Assembly_2_3_2030_16_40_12"))
  expect_equal(ex$pipeline, c("Rare Variant Analysis", "Guided Assembly"))
  expect_equal(ex$stamp, as.POSIXct(c("2030-01-15 09:05:07", "2030-02-03 16:40:12"), tz = "UTC"))
  expect_equal(ex$job_id, c(101L, 202L))
  expect_equal(ex$build, c("GRCh37", "GRCh38"))
})

test_that("ogm_exports() pairs the files of an export by time stamp", {
  ex <- ogm_exports(extdata())
  expect_equal(ex$smap, as.character(c(demo1("Annotated_SV.smap"), demo2("Annotated_SV.smap"))))
  # the DEMO1 CNV file has another name prefix than its smap
  expect_equal(ex$cnv, as.character(c(demo1("CNV.txt"), demo2("Annotated_CNV.txt"))))
  expect_equal(ex$aneuploidy, as.character(c(demo1("Aneuploidy.txt"), demo2("Aneuploidy.txt"))))
})

test_that("the paths from ogm_exports() go straight into the readers", {
  ex <- ogm_exports(extdata())
  expect_equal(nrow(read_smap(ex$smap)), 24)
  expect_equal(nrow(read_cnv(ex$cnv)), 8)
  expect_equal(nrow(read_aneuploidy(ex$aneuploidy)), 3)
})

test_that("the readers skip NA paths and stop when no file is left", {
  expect_equal(nrow(read_smap(c(NA, demo2("Annotated_SV.smap"), NA))), 5)
  expect_equal(nrow(read_cnv(c(demo1("CNV.txt"), NA))), 6)
  expect_equal(nrow(read_aneuploidy(c(NA, demo1("Aneuploidy.txt")))), 3)
  expect_error(read_cnv(NA_character_), "no files to read")
  expect_error(read_smap(character()), "no files to read")
})

test_that("ogm_exports() handles several and partial exports in one folder", {
  dir <- temp_dir()
  fs::file_create(fs::path(dir, c(
    "S1_-_Rare_Variant_Analysis_3_2_2030_10_0_0_Annotated_SV.smap",
    "S1_-_Rare_Variant_Analysis_3_2_2030_10_0_0_Aneuploidy.txt",
    "S1_-_De_novo_1_20_2030_8_30_15_CNV.txt",
    "S1_RareVariantAnalysis_12_31_2029_23_59_59_Annotated_SV.smap",
    "._S1_-_Rare_Variant_Analysis_3_2_2030_10_0_0_Annotated_SV.smap",
    "S1_report.pdf",
    "notes.txt"
  )))
  ex <- ogm_exports(dir)
  expect_equal(nrow(ex), 3)
  expect_equal(ex$stamp, as.POSIXct(c("2029-12-31 23:59:59", "2030-01-20 08:30:15",
                                      "2030-03-02 10:00:00"), tz = "UTC"))
  expect_equal(ex$pipeline, c("Rare Variant Analysis", "De novo", "Rare Variant Analysis"))
  expect_equal(is.na(ex$smap), c(FALSE, TRUE, FALSE))
  expect_equal(is.na(ex$cnv), c(TRUE, FALSE, TRUE))
  expect_equal(is.na(ex$aneuploidy), c(TRUE, TRUE, FALSE))
  expect_equal(ex$export[2], "S1_-_De_novo_1_20_2030_8_30_15")
  # these smap files are empty, so they name no job and no build
  expect_true(all(is.na(ex$job_id)))
  expect_true(all(is.na(ex$build)))
})

test_that("ogm_exports() stops when it cannot pair files", {
  dir <- temp_dir()
  fs::file_create(fs::path(dir, c(
    "A_-_Rare_Variant_Analysis_3_2_2030_10_00_00_CNV.txt",
    "B_-_Rare_Variant_Analysis_3_2_2030_10_00_00_CNV.txt"
  )))
  expect_error(ogm_exports(dir), "cannot pair files")
})

test_that("ogm_exports() returns no rows for a folder without exports", {
  ex <- ogm_exports(temp_dir())
  expect_equal(dim(ex), c(0, 9))
  expect_equal(
    names(ex),
    c("dir", "export", "pipeline", "stamp", "job_id", "build", "smap", "cnv", "aneuploidy")
  )
})
