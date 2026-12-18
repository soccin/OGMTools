test_that("read_cnv_raw() returns the Bionano columns as written", {
  raw <- read_cnv_raw(demo1("CNV.txt"))
  expect_equal(
    names(raw),
    c("file", "Id", "Chromosome", "Start", "End", "Width", "Type", "fractionalCopyNumber",
      "CopyNumber", "Confidence", "AlleleFreq", "Mask_overlap_fract", "Algorithm")
  )
  expect_equal(nrow(raw), 6)
  expect_type(raw$Start, "double")
  expect_type(raw$Type, "character")
  expect_equal(raw$Width, raw$End - raw$Start + 1)
})

test_that("read_cnv() adds the standard columns", {
  cnv <- read_cnv(demo1("CNV.txt"))
  expect_equal(
    names(cnv),
    c("file", "chrom", "start", "end", "direction", "cnf", "tcn", "confidence",
      "Id", "Width", "AlleleFreq", "Mask_overlap_fract", "Algorithm")
  )
  expect_equal(as.character(cnv$chrom), c("5", "5", "5", "9", "17", "X"))
  expect_equal(levels(cnv$chrom), c(1:22, "X", "Y"))
  expect_type(cnv$start, "integer")
  expect_type(cnv$end, "integer")
  expect_type(cnv$tcn, "integer")
  expect_equal(cnv$direction, c("gain", "gain", "gain", "loss", "gain", "loss"))
  expect_equal(cnv$cnf, c(2.8, 3.05, 2.6, 1.1, 12.6, 1.02))
  expect_equal(cnv$Width, cnv$end - cnv$start + 1)
  expect_identical(cnv, tidy_cnv(read_cnv_raw(demo1("CNV.txt"))))
})

test_that("read_cnv() reads annotated files and binds both flavors", {
  annotated <- read_cnv(demo2("Annotated_CNV.txt"))
  expect_equal(dim(annotated), c(2, 19))
  expect_equal(annotated$OverlapGenes, c("GENET;GENEW", "GENEX"))
  expect_equal(annotated$NearestNonOverlapGene, c("GENEY", NA))
  expect_equal(annotated$num_overlap_DGV_calls, c(12, 0))
  both <- read_cnv(c(demo1("CNV.txt"), demo2("Annotated_CNV.txt")))
  expect_equal(nrow(both), 8)
  expect_equal(names(both)[1:8], names(annotated)[1:8])
  expect_equal(sum(is.na(both$Width)), 2)
  expect_equal(sum(is.na(both$Size)), 6)
})

test_that("a CNV file without calls gives zero rows", {
  dir <- temp_dir()
  empty <- fs::path(dir, "none_CNV.txt")
  readr::read_lines(demo1("CNV.txt"), n_max = 3) |> readr::write_lines(empty)
  cnv <- read_cnv(empty)
  expect_equal(dim(cnv), c(0, 13))
  expect_s3_class(cnv$chrom, "factor")
  expect_type(cnv$start, "integer")
  expect_equal(nrow(read_cnv(c(empty, demo1("CNV.txt")))), 6)
  expect_equal(nrow(cnv_merge(cnv)), 0)
  expect_equal(names(cnv_merge(cnv)), c("file", "chrom", "direction", "start", "end", "size"))
})

test_that("read_cnv_raw() rejects a file that is not a CNV file", {
  expect_error(read_cnv_raw(demo1("Aneuploidy.txt")), "no column name line")
})

test_that("cnv_merge() merges segments closer than gap", {
  cnv <- read_cnv(demo1("CNV.txt"))
  merged <- cnv_merge(cnv)
  expect_equal(names(merged), c("file", "chrom", "direction", "start", "end", "size"))
  expect_equal(as.character(merged$chrom), c("5", "5", "9", "17", "X"))
  expect_equal(merged$start[1:2], c(10000000L, 40000000L))
  expect_equal(merged$end[1:2], c(15000000L, 42000000L))
  expect_equal(merged$size, merged$end - merged$start + 1L)
  # segments 3 and 4 are 300000 bp apart
  expect_equal(nrow(cnv_merge(cnv, gap = 300000)), 6)
  expect_equal(nrow(cnv_merge(cnv, gap = 300001)), 5)
  wide <- cnv_merge(cnv, gap = 3e7)
  expect_equal(nrow(wide), 4)
  expect_equal(wide$size[1], 32000001L)
})

test_that("cnv_merge() keeps gains and losses apart", {
  cnv <- read_cnv(demo1("CNV.txt")) |>
    mutate(direction = if_else(Id == 4, "loss", direction))
  expect_equal(nrow(cnv_merge(cnv)), 6)
})
