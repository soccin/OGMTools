test_that("sv_fusions() gives one row per two-gene fusion", {
  fusions <- read_smap(demo1("Annotated_SV.smap")) |> sv_fusions()
  expect_equal(fusions$sv_id, c(15L, 16L, 17L, 18L, 18L))
  expect_equal(fusions$gene1, c("GENEK", "GENEM", "GENEK", "GENEO", "GENEO"))
  expect_equal(fusions$gene2, c("GENEL", "GENEN", "GENEL", "GENEP", "GENEQ"))
  expect_equal(fusions$fusion, stringr::str_c(fusions$gene1, "-", fusions$gene2))
})

test_that("sv_fusions() drops items it cannot split into two genes", {
  fusions <- read_smap(demo1("Annotated_SV.smap")) |> sv_fusions()
  expect_false(any(stringr::str_detect(fusions$fusion, "GENE7")))
})

test_that("sv_genes() gives one row per call and gene", {
  genes <- read_smap(demo1("Annotated_SV.smap")) |> sv_genes()
  expect_equal(nrow(genes), 22)
  expect_equal(filter(genes, sv_id == 1)$gene, c("GENEA", "GENEB"))
  expect_equal(nrow(distinct(genes, sv_id, gene)), 22)
  expect_false("genes" %in% names(genes))
})

test_that("sv_collapse() keeps the best call of each repeated SV", {
  sv <- read_smap(demo1("Annotated_SV.smap"))
  one <- sv_collapse(sv)
  expect_equal(nrow(one), 16)
  expect_equal(names(one), c(names(sv), "n_calls"))
  expect_equal(setdiff(sv$sv_id, one$sv_id), c(2L, 3L, 17L))
  expect_equal(filter(one, n_calls > 1)$sv_id, c(1L, 15L))
  expect_equal(filter(one, n_calls > 1)$n_calls, c(3L, 2L))
  expect_equal(sum(one$n_calls), nrow(sv))
})

test_that("sv_collapse() applies window and overlap", {
  sv <- read_smap(demo1("Annotated_SV.smap"))
  expect_equal(nrow(sv_collapse(sv, window = 100)), 19)
  # call 4 shares one breakpoint with calls 1 to 3 but spans 20 times more
  expect_equal(nrow(sv_collapse(sv, window = 1e6)), 16)
  wide <- sv_collapse(sv, window = 1e6, overlap = 0)
  expect_equal(nrow(wide), 15)
  expect_equal(filter(wide, sv_id == 1)$n_calls, 4L)
  # calls 5 and 6 are close but do not overlap
  expect_true(all(c(5L, 6L) %in% wide$sv_id))
})

test_that("sv_collapse() never joins calls from different files", {
  dir <- temp_dir()
  copy <- fs::file_copy(demo1("Annotated_SV.smap"), fs::path(dir, "copy_Annotated_SV.smap"))
  sv <- read_smap(c(demo1("Annotated_SV.smap"), copy))
  expect_equal(nrow(sv_collapse(sv)), 32)
})

test_that("the SV functions accept a table without rows", {
  none <- read_smap(demo1("Annotated_SV.smap")) |> filter(FALSE)
  expect_equal(nrow(sv_collapse(none)), 0)
  expect_true("n_calls" %in% names(sv_collapse(none)))
  expect_equal(nrow(sv_fusions(none)), 0)
  expect_equal(nrow(sv_genes(none)), 0)
})
