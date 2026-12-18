test_that("read_aneuploidy_raw() returns the Bionano columns as written", {
  raw <- read_aneuploidy_raw(demo1("Aneuploidy.txt"))
  expect_equal(names(raw), c("file", "chr", "types", "fractChrLen", "score", "fractCN"))
  expect_equal(raw$chr, c(8, 21, 23))
  expect_equal(raw$types, c("gain", "gain", "loss"))
})

test_that("read_aneuploidy() adds the standard columns", {
  whole <- read_aneuploidy(demo1("Aneuploidy.txt"))
  expect_equal(names(whole), c("file", "chrom", "direction", "frac_chr_len", "cnf", "score"))
  expect_equal(as.character(whole$chrom), c("8", "21", "X"))
  expect_equal(levels(whole$chrom), c(1:22, "X", "Y"))
  expect_equal(whole$direction, c("gain", "gain", "loss"))
  expect_equal(whole$frac_chr_len, c(1, 0.82, 0.994))
  expect_equal(whole$cnf, c(2.95, 2.03, 1.1))
  expect_equal(whole$score, c(1, 0.0021, 0.87))
  expect_identical(whole, tidy_aneuploidy(read_aneuploidy_raw(demo1("Aneuploidy.txt"))))
})

test_that("an aneuploidy file without calls gives zero rows", {
  none <- read_aneuploidy(demo2("Aneuploidy.txt"))
  expect_equal(dim(none), c(0, 6))
  expect_equal(names(none), c("file", "chrom", "direction", "frac_chr_len", "cnf", "score"))
  expect_s3_class(none$chrom, "factor")
  both <- read_aneuploidy(c(demo2("Aneuploidy.txt"), demo1("Aneuploidy.txt")))
  expect_equal(nrow(both), 3)
})

test_that("read_aneuploidy_raw() rejects a file that is not an aneuploidy file", {
  expect_error(read_aneuploidy_raw(demo1("CNV.txt")), "no column name line")
})

test_that("aneuploidy_as_cnv() spans the whole chromosome", {
  whole <- read_aneuploidy(demo1("Aneuploidy.txt")) |>
    aneuploidy_as_cnv(extdata("GRCh37.fa.fai"))
  expect_equal(names(whole)[1:5], c("file", "chrom", "start", "end", "direction"))
  expect_equal(whole$start, c(1L, 1L, 1L))
  expect_equal(whole$end, c(146364022L, 48129895L, 155270560L))
})

test_that("aneuploidy_as_cnv() reads an index without the chr prefix", {
  dir <- temp_dir()
  fai <- fs::path(dir, "b37.fa.fai")
  readr::read_lines(extdata("GRCh37.fa.fai")) |>
    stringr::str_remove("^chr") |>
    readr::write_lines(fai)
  whole <- read_aneuploidy(demo1("Aneuploidy.txt")) |> aneuploidy_as_cnv(fai)
  expect_equal(whole$end, c(146364022L, 48129895L, 155270560L))
})

test_that("aneuploidy calls bind to CNV segments and merge with them", {
  whole <- read_aneuploidy(demo1("Aneuploidy.txt")) |>
    aneuploidy_as_cnv(extdata("GRCh37.fa.fai"))
  all_calls <- bind_rows(segment = read_cnv(demo1("CNV.txt")), chromosome = whole, .id = "source")
  expect_equal(count(all_calls, source)$n, c(3, 6))
  expect_s3_class(all_calls$chrom, "factor")
  # the X loss segment lies inside the X aneuploidy call
  expect_equal(nrow(cnv_merge(all_calls)), 8)
  merged <- all_calls |>
    mutate(sample = fs::path_file(fs::path_dir(file))) |>
    cnv_merge(by = sample)
  expect_equal(names(merged), c("sample", "chrom", "direction", "start", "end", "size"))
  expect_equal(nrow(merged), 7)
  expect_equal(filter(merged, chrom == "X")$size, 155270560L)
})
