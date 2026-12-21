# SPEC section 4.4: I1 to I7.

INV_COLS <- c("sv_id", "chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2",
              "link_id", "link_start", "link_end")

wrn_05 <- function(file, ids) {
  n <- length(ids)
  str_glue("{file}: {n} inversion row(s) not in a valid record, ",
           "kept with NA strands: SmapEntryID {str_flatten(ids, ', ')}")
}

# Both rows are kept, with NA strands, NA links and WRN-05.
expect_not_a_record <- function(..., pos1, pos2) {
  file <- smap_file(...)
  rows <- list(...)
  ids <- as.integer(purrr::map_chr(rows, "SmapEntryID"))
  expect_warnings(sv <- read_smap(file), wrn_05(file, ids))
  expect_columns(sv, tibble(
    sv_id = ids, svtype = "INV", pos1 = as.integer(pos1), strand1 = NA_character_,
    pos2 = as.integer(pos2), strand2 = NA_character_,
    link_start = NA_integer_, link_end = NA_integer_
  ))
}

test_that("the worked examples of 4.4", {
  row <- inv(1, 164046695, 167028233, 2)
  expect_no_warning(sv <- read_smap(smap_file(row, partial(2, 167339963, 1))))
  expect_identical(sv[INV_COLS], tibble(
    sv_id = 1L, chrom1 = chrom(1), pos1 = 164046695L, strand1 = "+", chrom2 = chrom(1),
    pos2 = 167339963L, strand2 = "+", link_id = 2L, link_start = 167339963L, link_end = NA_integer_
  ))
  # mirror case; the partial row comes first in the file
  expect_no_warning(sv <- read_smap(smap_file(partial(2, 163900000, 1), row)))
  expect_identical(sv[INV_COLS], tibble(
    sv_id = 1L, chrom1 = chrom(1), pos1 = 163900000L, strand1 = "-", chrom2 = chrom(1),
    pos2 = 167028233L, strand2 = "-", link_id = 2L, link_start = 163900000L, link_end = NA_integer_
  ))
  expect_not_a_record(row, partial(2, "167028233.4", 1),
                      pos1 = c(164046695, 167028233), pos2 = c(167028233, NA))
})

test_that("inversion_nbase and inversion_repeat make a record", {
  for (type in c("inversion_nbase", "inversion_repeat")) {
    sv <- read_smap(smap_file(inv(1, 100, 100, 2, type = type), partial(2, 300, 1)))
    expect_columns(sv, tibble(sv_id = 1L, pos1 = 100L, strand1 = "+", pos2 = 300L))
  }
})

test_that("coordinates that do not fit the geometry are not a record", {
  # partial inside the interval, and equal to its lower end
  expect_not_a_record(inv(1, 100, 200, 2), partial(2, 150, 1), pos1 = c(100, 150), pos2 = c(200, NA))
  expect_not_a_record(inv(1, 100, 200, 2), partial(2, 100, 1), pos1 = c(100, 100), pos2 = c(200, NA))
  # partial without a position
  expect_not_a_record(inv(1, 100, 200, 2), partial(2, -1, 1), pos1 = c(100, NA), pos2 = c(200, NA))
  # interval without an end, and with its ends in the wrong order
  expect_not_a_record(inv(1, 100, -1, 2), partial(2, 300, 1), pos1 = c(100, 300), pos2 = c(NA, NA))
  expect_not_a_record(inv(1, 200, 100, 2), partial(2, 300, 1), pos1 = c(200, 300), pos2 = c(100, NA))
})

test_that("links that do not make a record", {
  expect_not_a_record(inv(1, 100, 200, 1), pos1 = 100, pos2 = 200) # to itself
  expect_not_a_record(inv(1, 100, 200, -1), pos1 = 100, pos2 = 200) # none
  expect_not_a_record(inv(1, 100, 200, 9), pos1 = 100, pos2 = 200) # to no row
  # not mutual
  expect_not_a_record(inv(1, 100, 200, 2), partial(2, 300, -1), pos1 = c(100, 300), pos2 = c(200, NA))
  # two partials; one row needs a link, or the file states no build
  expect_not_a_record(partial(1, 100, 2, UCSC_web_link1 = "db=hg19"), partial(2, 300, 1), pos1 = c(100, 300), pos2 = c(NA, NA))
  # other chromosome, unknown chromosome
  expect_not_a_record(inv(1, 100, 200, 2), partial(2, 300, 1, RefcontigID1 = 2),
                      pos1 = c(100, 300), pos2 = c(200, NA))
  expect_not_a_record(inv(1, 100, 200, 2, RefcontigID1 = -1), partial(2, 300, 1, RefcontigID1 = -1),
                      pos1 = c(100, 300), pos2 = c(200, NA))
  # a type that makes no record with a partial
  expect_not_a_record(inv(1, 100, 200, 2, type = "inversion_paired"), partial(2, 300, 1),
                      pos1 = c(100, 300), pos2 = c(200, NA))
})

test_that("a second partial that names the interval row is not folded", {
  file <- smap_file(inv(1, 100, 200, 2), partial(2, 300, 1), partial(3, 400, 1))
  expect_warnings(sv <- read_smap(file), wrn_05(file, 3))
  expect_columns(sv, tibble(sv_id = c(1L, 3L), pos1 = c(100L, 400L), strand1 = c("+", NA),
                            pos2 = c(300L, NA), link_id = c(2L, 1L)))
})

test_that("a link from a deletion has no meaning", {
  file <- smap_file(sv_row(1, LinkID = 2), sv_row(2, LinkID = 1))
  expect_no_warning(sv <- read_smap(file))
  expect_columns(sv, tibble(link_id = 2:1, link_start = NA_integer_, link_end = NA_integer_))
})

test_that("links stay within their file; the two rows can be on different maps", {
  a <- smap_file(inv(1, 100, 200, 2, QryContigID = 5), partial(2, 300, 1, QryContigID = 6))
  b <- smap_file(sv_row(1), sv_row(2))
  expect_no_warning(sv <- read_smap(c(b, a)))
  expect_columns(sv, tibble(file = c(b, b, a), sv_id = c(1L, 2L, 1L), pos2 = c(2000L, 2000L, 300L)))
})

test_that("a paired record is two junctions", {
  paired <- \(id, start, end, link) inv(id, start, end, link, type = "inversion_paired")
  # the upper row comes first in the file
  expect_no_warning(sv <- read_smap(smap_file(paired(1, 500, 600, 2), paired(2, 100, 200, 1))))
  expect_identical(sv[INV_COLS], tibble(
    sv_id = 1:2, chrom1 = chrom(c(1, 1)), pos1 = c(200L, 100L), strand1 = c("-", "+"),
    chrom2 = chrom(c(1, 1)), pos2 = c(600L, 500L), strand2 = c("-", "+"),
    link_id = 2:1, link_start = c(100L, 500L), link_end = c(200L, 600L)
  ))
  # intervals that touch are valid
  expect_no_warning(sv <- read_smap(smap_file(paired(1, 100, 200, 2), paired(2, 200, 300, 1))))
  expect_columns(sv, tibble(pos1 = c(100L, 200L), pos2 = c(200L, 300L), strand1 = c("+", "-")))
  # equal RefStartPos: the lower sv_id is the lower row (D28)
  expect_no_warning(sv <- read_smap(smap_file(paired(8, 100, 300, 7), paired(7, 100, 100, 8))))
  expect_columns(sv, tibble(sv_id = 8:7, pos1 = c(100L, 100L), pos2 = c(300L, 100L),
                            strand1 = c("-", "+")))
  # so the same intervals with the IDs exchanged are no record
  expect_not_a_record(paired(7, 100, 300, 8), paired(8, 100, 100, 7),
                      pos1 = c(100, 100), pos2 = c(300, 100))
  # intervals that overlap
  expect_not_a_record(paired(1, 100, 201, 2), paired(2, 200, 300, 1),
                      pos1 = c(100, 200), pos2 = c(201, 300))
})

test_that("I7 applies to every file class", {
  file <- smap_file(inv(1, 100, 200, 2), partial(2, 300, 1), version = "0.9", pipeline = "rvp")
  expect_identical(read_smap(file)$strand1, "+")
})
