# SPEC section 8.1: EV1 to EV4.

RVP <- list(version = "0.9", pipeline = "rvp")

# Events of one smap with the given data lines, without warnings.
events <- function(...) {
  file <- smap_file(...)
  suppressWarnings(ogm_events(ogm_exports(fs::path_dir(file))))
}
groups <- function(...) events(...)$sv_ids

test_that("columns, order and types of 8.6", {
  ev <- events(sv_row(1))
  types <- c(
    export_name = "character", stamp = "character", smap_version = "character",
    pipeline = "character", file = "character", event_id = "integer", sv_ids = "character",
    n_calls = "integer", n_maps = "integer", svtype = "character", svtype_raw = "character",
    build = "character", chrom1 = "factor", pos1 = "integer", strand1 = "character",
    chrom2 = "factor", pos2 = "integer", strand2 = "character", svlen = "integer",
    svlen_min = "integer", svlen_max = "integer", confidence = "numeric", vaf = "numeric",
    ctrl_pct = "numeric", genes = "character", fusion = "character", masked = "logical",
    low_confidence = "logical", poor_support = "logical"
  )
  expect_identical(purrr::map_chr(ev, class), types)
  expect_identical(purrr::map_chr(ev[0, ], class), purrr::map_chr(events(), class))
  expect_identical(levels(ev$chrom1), as.character(c(1:22, "X", "Y")))
})

test_that("ERR-22: exports lacks a column; more columns are accepted", {
  ex <- ogm_exports(extdata())
  for (f in list(ogm_events, ogm_segments)) {
    expect_error_text(f(select(ex, -"stamp", -"cnv")),
                      "exports lacks column(s) of ogm_exports(): stamp, cnv")
    expect_identical(f(mutate(ex, sample = "s", i = 1, exports = 2)), f(ex))
    # the order of the rows has no effect
    expect_identical(f(ex[2:1, ]), f(ex))
  }
})

test_that("EV1: calls at identical positions", {
  # positions are compared after rounding
  expect_identical(groups(sv_row(1), sv_row(2, RefStartPos = "999.5")), "1;2")
  expect_identical(groups(sv_row(1), sv_row(2, RefStartPos = "999.4")), c("2", "1"))
  expect_identical(groups(sv_row(1), sv_row(2, Type = "insertion")), c("1", "2"))
  expect_identical(groups(sv_row(1, RefStartPos = -1), sv_row(2, RefStartPos = -1)), c("1", "2"))
  expect_identical(groups(sv_row(1, Type = "end"), sv_row(2, Type = "end")), c("1", "2"))
  dup <- \(id, type, ...) sv_row(id, Type = type, ...)
  expect_identical(groups(dup(1, "duplication"), dup(2, "duplication_split", SVsize = 9),
                          dup(3, "duplication_inverted"), dup(4, "duplication_inverted")),
                   c("1;2", "3;4"))
  # IDs in order as numbers and without exponent
  expect_identical(groups(sv_row(100000), sv_row(9), sv_row(10)), "9;10;100000")
})

test_that("EV1: the strand condition", {
  # checked class: strands count, not the raw Orientation
  expect_identical(groups(tra(1, 1, 10, 2, 20, "+/+"), tra(2, 2, 20, 1, 10, "-/-"),
                          tra(3, 1, 10, 2, 20, "-/-")), c("1;2", "3"))
  # NA strands: same raw Orientation and same raw order
  rvp <- \(...) do.call(groups, c(list(...), RVP))
  expect_identical(rvp(tra(1, 1, 10, 2, 20, "+/+"), tra(2, 1, 10, 2, 20, "+/+")), "1;2")
  expect_identical(rvp(tra(1, 1, 10, 2, 20, "+/+"), tra(2, 1, 10, 2, 20, "-/-")), c("1", "2"))
  expect_identical(rvp(tra(1, 1, 10, 2, 20, "+/+"), tra(2, 2, 20, 1, 10, "+/+")), c("1", "2"))
  expect_identical(rvp(tra(1, 2, 20, 1, 10, "+/+"), tra(2, 2, 20, 1, 10, "+/+")), "1;2")
  # no or an invalid Orientation: an event of its own in every class
  odd <- list(tra(1, 1, 10, 2, 20, "NA"), tra(2, 1, 10, 2, 20, "NA"),
              tra(3, 1, 10, 2, 20, "+/x"), tra(4, 1, 10, 2, 20, "+/x"))
  expect_identical(do.call(groups, odd), c("1", "2", "3", "4"))
  expect_identical(do.call(rvp, odd), c("1", "2", "3", "4"))
  # inversion records with the same junction and another inner end
  records <- list(inv(1, 100, 200, 2), partial(2, 300, 1), inv(3, 100, 250, 4), partial(4, 300, 3))
  expect_identical(do.call(groups, records), "1;3")
  expect_identical(do.call(rvp, records), "1;3")
  # inversion rows without a record
  expect_identical(groups(inv(1, 100, 200, -1), inv(2, 100, 200, -1)), c("1", "2"))
})

test_that("EV1: the size condition", {
  sized <- \(id, size, ...) sv_row(id, SVsize = size, ...)
  expect_identical(groups(sized(1, 2000), sized(2, 1400), sized(3, 1000), sized(4, 1200)),
                   c("1", "2;3;4"))
  expect_identical(groups(sized(1, 2000, Type = "insertion"), sized(2, 1000, Type = "insertion")),
                   c("1", "2"))
  # no or zero size: an event of its own
  expect_identical(groups(sized(1, 0), sized(2, 0), sized(3, -1), sized(4, -1)),
                   c("1", "2", "3", "4"))
  # no size condition for duplications
  expect_identical(groups(sized(1, 10, Type = "duplication"), sized(2, 99, Type = "duplication")),
                   "1;2")
  # sizes near the integer limit
  expect_identical(groups(sized(1, 2000000000), sized(2, 1999999999)), "1;2")
})

test_that("EV2: the lead call and the values of an event", {
  ev <- events(
    sv_row(4, Confidence = "0.5", SVsize = 500, VAF = "0.4", QryContigID = 1),
    sv_row(3, Confidence = "0.9", SVsize = 520, VAF = "0.3", QryContigID = 1),
    sv_row(2, Confidence = "0.9", SVsize = 510, VAF = "0.2", QryContigID = 2),
    sv_row(1, Confidence = -1, SVsize = 490, VAF = "0.1", QryContigID = 2),
    extra = c(VAF = "float")
  )
  expect_columns(ev, tibble(
    event_id = 2L, sv_ids = "1;2;3;4", n_calls = 4L, n_maps = 2L, svlen = 510L,
    svlen_min = 490L, svlen_max = 520L, confidence = 0.9, vaf = 0.2
  ))
  # no call has a confidence: the lowest sv_id
  expect_identical(events(sv_row(7, Confidence = -1), sv_row(5, Confidence = -1))$event_id, 5L)
  # svtype_raw of the lead call
  ev <- events(sv_row(1, Type = "duplication", Confidence = "0.1"),
               sv_row(2, Type = "duplication_split", Confidence = "0.2"))
  expect_columns(ev, tibble(svtype = "DUP", svtype_raw = "duplication_split"))
})

test_that("EV2: flags", {
  extra <- c(Found_in_self_molecules = "string", Fail_assembly_chimeric_score = "string")
  flag <- \(...) {
    rows <- purrr::imap(list(...), \(x, i) {
      value <- if (is.na(x)) c("yes", "-") else if (x) c("no", "pass") else c("yes", "pass")
      sv_row(i, Found_in_self_molecules = value[1], Fail_assembly_chimeric_score = value[2])
    })
    ev <- do.call(events, c(rows, list(extra = extra)))
    expect_identical(nrow(ev), 1L)
    ev$poor_support
  }
  expect_identical(flag(TRUE, TRUE), TRUE)
  expect_identical(flag(TRUE, FALSE), FALSE)
  expect_identical(flag(TRUE, NA), NA)
  expect_identical(flag(NA, FALSE), FALSE)
  expect_identical(flag(NA, NA), NA)
  # each flag by itself: every call fails one filter, no flag is TRUE
  ev <- events(
    sv_row(1, Type = "deletion_nbase", Found_in_self_molecules = "yes", Fail_assembly_chimeric_score = "pass"),
    sv_row(2, Found_in_self_molecules = "no", Fail_assembly_chimeric_score = "pass"), extra = extra
  )
  expect_columns(ev, tibble(sv_ids = "1;2", masked = FALSE, poor_support = FALSE))
})

test_that("EV4 and the order of the rows", {
  dir <- temp_dir()
  a <- smap_file(sv_row(1, RefcontigID1 = 10, RefcontigID2 = 10), sv_row(2, RefcontigID1 = 2, RefcontigID2 = 2),
                 sv_row(3, RefcontigID1 = -1), sv_row(4, RefStartPos = -1), sv_row(5), sv_row(6),
                 name = smap_name("Z"), dir = fs::path(dir, "a"))
  b <- smap_file(sv_row(1), name = smap_name("A"), dir = fs::path(dir, "b"))
  ev <- ogm_events(ogm_exports(dir))
  expect_identical(ev$file, c(a, a, a, a, a, b))
  expect_identical(ev$sv_ids, c("5;6", "4", "2", "1", "3", "1"))
  expect_identical(ev$export_name, c("Z", "Z", "Z", "Z", "Z", "A"))
  expect_identical(summarize(ev, n = sum(n_calls), .by = "file")$n, c(6L, 1L))
})
