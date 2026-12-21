# SPEC section 7 and H6: ogm_exports().

EXPORTS <- c("export_name", "stamp", "folder", "names_agree", "class", "problem",
             "smap_version", "pipeline", "job_id", "build", "smap", "cnv", "aneuploidy")

test_that("columns and types of 8.6, also without a file", {
  expect_no_warning(none <- ogm_exports(temp_dir()))
  expect_identical(names(none), EXPORTS)
  expect_identical(nrow(none), 0L)
  types <- purrr::map_chr(none, typeof)
  expect_identical(unname(types), replace(rep("character", 13), 4, "logical"))
  expect_no_warning(ex <- ogm_exports(extdata()))
  expect_identical(purrr::map_chr(ex, typeof), types)
  expect_identical(nrow(ogm_events(none)), 0L)
  expect_identical(nrow(ogm_segments(none)), 0L)
})

test_that("the exports of inst/extdata", {
  ex <- ogm_exports(extdata())
  expect_columns(ex, tibble(
    export_name = c("DEMO1_-_Rare_Variant_Analysis", "DEMO2_-_Guided_Assembly"),
    stamp = c("_1_15_2030_9_5_7", "_2_3_2030_16_40_12"), names_agree = TRUE,
    class = c("contradicted", "checked"), problem = NA_character_, job_id = c("101", "202"),
    build = c("GRCh37", "GRCh38")
  ))
  expect_no_warning(ogm_events(ex))
  expect_no_warning(ogm_segments(ex))
})

test_that("ERR-40, ERR-20: the argument path", {
  expect_error_text(ogm_exports(character()), "path must name at least one folder")
  expect_error_text(ogm_exports(NULL), "path must name at least one folder")
  expect_error_text(ogm_exports(c(temp_dir(), NA)), "path must name at least one folder")
  expect_error_text(ogm_exports(c(temp_dir(), "no_such_folder")), "no_such_folder: no such folder")
})

test_that("E2: which files count, and the parts of their names", {
  dir <- temp_dir()
  smap_file(sv_row(1), name = "A_-_Rare_Variant_Analysis1_16_2030_10_07_23_AM_2_22_2030_11_0_43_Annotated_SV.smap",
            dir = fs::path(dir, "x", ".hidden", "y"))
  smap_file(sv_row(1), name = "._A_2_22_2030_11_0_43_Annotated_SV.smap", dir = dir)
  write_file("x", "A_2_22_2030_11_0_43_SV.smap", dir)
  write_file("x", "A_2_22_2030_11_0_43_CNV.txt.bak", dir)
  # a folder with the name of a file, and links
  other <- temp_dir()
  target <- cnv_file(segment(1), name = "x", dir = other)
  fs::dir_create(fs::path(dir, "B_1_1_2025_1_1_1_CNV.txt"))
  fs::link_create(other, fs::path(dir, "C_1_1_2025_1_1_1_CNV.txt"))
  fs::link_create(target, fs::path(dir, "D_1_1_2025_1_1_1_CNV.txt"))
  cnv_file(segment(1), name = "E_1_1_2025_1_1_1_CNV.txt", dir = other)
  fs::link_create(other, fs::path(dir, "link"))
  ex <- ogm_exports(dir)
  expect_columns(ex, tibble(
    export_name = c("A_-_Rare_Variant_Analysis1_16_2030_10_07_23_AM", "D"),
    stamp = c("_2_22_2030_11_0_43", "_1_1_2025_1_1_1"),
    folder = as.character(c(fs::path(dir, "x", ".hidden", "y"), dir))
  ))
})

test_that("a file found through two entries of path is listed once", {
  dir <- temp_dir()
  sub <- as.character(fs::path(dir, "sub"))
  smap_file(sv_row(1), dir = sub)
  expect_identical(nrow(ogm_exports(c(dir, dir))), 1L)
  expect_identical(ogm_exports(c(dir, sub))$folder, sub)
  expect_identical(nrow(ogm_exports(c(sub, dir))), 1L)
  # the first entry that leads to it gives the path
  odd <- str_c(dir, "/../", fs::path_file(dir))
  expect_identical(ogm_exports(c(sub, odd))$folder, sub)
})

test_that("two exports in one folder; order of the rows", {
  dir <- temp_dir()
  smap_file(sv_row(1), name = smap_name("b"), dir = dir)
  aneu_file(name = str_c("b", TEST_STAMP, "_Aneuploidy.txt"), dir = dir)
  smap_file(sv_row(1), name = smap_name("a", "_1_2_2025_3_4_6"), dir = dir)
  smap_file(sv_row(1), name = smap_name("B", "_1_2_2025_3_4_7"), dir = dir)
  smap_file(sv_row(1), name = smap_name("b", ""), dir = dir)
  ex <- suppressWarnings(ogm_exports(dir))
  # C locale: capital letters first; NA last
  expect_columns(ex, tibble(
    export_name = c("B", "a", "b", "b"),
    stamp = c("_1_2_2025_3_4_7", "_1_2_2025_3_4_6", TEST_STAMP, NA)
  ))
  expect_identical(is.na(ex$aneuploidy), c(TRUE, TRUE, FALSE, TRUE))
})

test_that("D21, D35: names_agree, with WRN-11", {
  # The first two pairs differ as the pairs of E1 do. The names are made up:
  # by section 1 the package holds no sample name of the data set.
  pairs <- list(
    c("DEMO3_-_Rare_Variant_Analysis1_16_2030_10_07_23_AM",
      "DEMO3___Rare_Variant_Analysis1_16_2030_10_07_23_AM"),
    c("DEMO4_-_Rare_Variant_Analysis", "DEMO4-_Rare_Variant_Analysis"),
    c("X", "Y")
  )
  for (pair in pairs) {
    dir <- temp_dir()
    smap <- smap_file(sv_row(1), name = smap_name(pair[1]), dir = dir)
    cnv <- cnv_file(segment(1), name = str_c(pair[2], TEST_STAMP, "_CNV.txt"), dir = dir)
    expect_warnings(ex <- ogm_exports(dir), str_glue(
      "files of one export differ in name, export_name is '{pair[1]}': {smap}, {cnv}"))
    expect_columns(ex, tibble(export_name = pair[1], names_agree = FALSE, smap = smap, cnv = cnv))
  }
})

test_that("ERR-21: two exports with one key", {
  dir <- temp_dir()
  smap <- smap_file(sv_row(1), dir = fs::path(dir, "a"))
  cnv_file(segment(1), name = str_c("S", TEST_STAMP, "_Annotated_CNV.txt"), dir = fs::path(dir, "b"))
  aneu_file(name = str_c("S", TEST_STAMP, "_Aneuploidy.txt"), dir = fs::path(dir, "b"))
  text <- str_glue(
    "two exports have the same export_name 'S' and stamp '{TEST_STAMP}': ",
    "'{dir}/a' (S{TEST_STAMP}_Annotated_SV.smap) and ",
    "'{dir}/b' (S{TEST_STAMP}_Annotated_CNV.txt, S{TEST_STAMP}_Aneuploidy.txt). ",
    "Move the files into one folder or use a narrower path. See SPEC section 7, E6.")
  expect_error_text(ogm_exports(dir), text)
  # the output functions check the key again
  both <- bind_rows(ogm_exports(fs::path(dir, "a")), suppressWarnings(ogm_exports(fs::path(dir, "b"))))
  expect_error_text(ogm_events(both), text)
  expect_error_text(ogm_segments(both), text)
})

test_that("H6: files without a stamp, with WRN-14", {
  dir <- temp_dir()
  smap <- smap_file(sv_row(1), name = "S_Annotated_SV.smap", dir = dir)
  aneu <- aneu_file(name = "T_Aneuploidy.txt", dir = dir)
  expect_warnings(ex <- ogm_exports(dir), str_glue(
    "{c(smap, aneu)}: no time stamp in the file name, the file is its own export"))
  expect_columns(ex, tibble(export_name = c("S", "T"), stamp = NA_character_,
                            names_agree = TRUE, build = c("GRCh37", NA)))
  # the same name twice is one key twice
  aneu_file(name = "S_Aneuploidy.txt", dir = dir)
  expect_match(error_text(ogm_exports(dir)), "same export_name 'S' and stamp 'NA'")
})

test_that("H6: a pairing conflict in one kind, with WRN-12", {
  dir <- temp_dir()
  smap_file(sv_row(1), name = smap_name("A"), dir = dir)
  smap_file(sv_row(1), name = smap_name("B"), dir = dir)
  cnv <- cnv_file(segment(1), name = str_c("C", TEST_STAMP, "_CNV.txt"), dir = dir)
  aneu <- aneu_file(name = str_c("C", TEST_STAMP, "_Aneuploidy.txt"), dir = dir)
  expect_warnings(ex <- ogm_exports(dir), str_glue(
    "'{dir}' holds more than one smap file with stamp '{TEST_STAMP}', each of them is its own export: ",
    "A{TEST_STAMP}_Annotated_SV.smap, B{TEST_STAMP}_Annotated_SV.smap"))
  expect_columns(ex, tibble(export_name = c("A", "B", "C"), cnv = c(NA, NA, cnv),
                            aneuploidy = c(NA, NA, aneu), build = c("GRCh37", "GRCh37", NA)))
  expect_error_text(ogm_segments(ex), str_glue(
    "export 'C' (stamp '{TEST_STAMP}') has a CNV or an aneuploidy file and no build. ",
    "See SPEC section 8.2, SG1."))
})

test_that("H6: a pairing conflict in two kinds", {
  dir <- temp_dir()
  smap_file(sv_row(1), name = smap_name("A"), dir = dir)
  # a plain and an annotated CNV file are both of the kind CNV
  cnv_file(segment(1), name = str_c("B", TEST_STAMP, "_CNV.txt"), dir = dir)
  cnv_file(segment(1), name = str_c("C", TEST_STAMP, "_Annotated_CNV.txt"), dir = dir)
  aneu_file(name = str_c("D", TEST_STAMP, "_Aneuploidy.txt"), dir = dir)
  aneu_file(name = str_c("E", TEST_STAMP, "_Aneuploidy.txt"), dir = dir)
  expect_warnings(ex <- ogm_exports(dir), str_glue(
    "'{dir}' holds more than one {c('CNV', 'aneuploidy')} file with stamp '{TEST_STAMP}', ",
    "each of them is its own export: ",
    "{c('B', 'D')}{TEST_STAMP}_{c('CNV', 'Aneuploidy')}.txt, ",
    "{c('C', 'E')}{TEST_STAMP}_{c('Annotated_CNV', 'Aneuploidy')}.txt"))
  expect_identical(ex$export_name, c("A", "B", "C", "D", "E"))
})

test_that("E2: the build comes from the content of the CNV file, whatever its name (D42)", {
  dir <- temp_dir()
  rows <- segment(1, ISCN = "ogm[GRCh38]", UCSC_web_link1 = "db=hg38")
  cnv_file(rows, header = c("# a /jobs/x", "# b /jobs/77/ /jobs/78/"), dir = dir)
  expect_columns(ogm_exports(dir), tibble(build = "GRCh38", job_id = "77", class = NA_character_))
  # a smap without data rows states no build
  smap_file(dir = dir, job = 77)
  expect_columns(ogm_exports(dir), tibble(build = "GRCh38", job_id = "77", class = "checked"))
  dir <- temp_dir()
  smap_file(dir = dir)
  expect_columns(ogm_exports(dir), tibble(build = NA_character_, problem = NA_character_))
  # a smap without a job number: the job of the CNV file
  dir <- temp_dir()
  write_file(smap_lines(sv_row(1))[-3], smap_name(), dir)
  cnv_file(segment(1), header = "# /jobs/5", dir = dir)
  expect_columns(ogm_exports(dir), tibble(build = "GRCh37", job_id = "5"))
})

test_that("PRB-01, PRB-02: files that contradict each other", {
  counted <- "1 export(s) cannot be read; see the columns class and problem"
  dir <- temp_dir()
  smap_file(sv_row(1), dir = dir)
  cnv_file(segment(1, ISCN = "ogm[GRCh38]", UCSC_web_link1 = "db=hg38"),
           header = "# /jobs/42", dir = dir)
  expect_warnings(ex <- ogm_exports(dir), counted)
  expect_columns(ex, tibble(problem = "the smap states GRCh37 and the CNV file states GRCh38",
                            build = NA_character_, class = "checked", job_id = "41"))
  dir <- temp_dir()
  smap_file(sv_row(1), dir = dir)
  cnv_file(segment(1), header = "# /jobs/42", dir = dir)
  expect_warnings(ex <- ogm_exports(dir), counted)
  expect_identical(ex$problem, "the smap names job 41 and the CNV file names job 42")
})

test_that("D18, D24: a file that cannot be read is listed", {
  dir <- temp_dir()
  smap <- smap_file(sv_row(1), dir = dir)
  aneu <- aneu_file(c(1, "gain", 1, "x", 3), dir = dir)
  cnv <- cnv_file(segment("x"), dir = dir)
  # the first error in the order smap, CNV, aneuploidy
  ex <- suppressWarnings(ogm_exports(dir))
  text <- str_glue("{cnv}: line 3, column 'Id': 'x' is not a valid ID (a whole number from 0 to 2147483647)")
  expect_columns(ex, tibble(problem = as.character(text), class = "checked", build = NA_character_))
  # the output functions refuse the row
  refused <- str_glue("export 'S' (stamp '{TEST_STAMP}') cannot be read: {text} ",
                      "Leave such rows out, for example with filter(exports, is.na(problem)).")
  expect_error_text(ogm_events(ex), refused)
  expect_error_text(ogm_segments(ex), refused)
  expect_identical(nrow(ogm_events(filter(ex, is.na(problem)))), 0L)

  # a link to a file that is gone (ERR-30)
  dir <- temp_dir()
  gone <- as.character(fs::path(dir, smap_name()))
  fs::link_create(fs::path(dir, "gone"), gone)
  ex <- suppressWarnings(ogm_exports(dir))
  expect_columns(ex, tibble(problem = as.character(str_glue("{gone}: cannot open the file")),
                            class = "unknown", smap = gone))
})

test_that("warnings of the readers are not given; those of ogm_exports() come by ID", {
  dir <- temp_dir()
  smap_file(sv_row(1, Type = "odd"), name = smap_name("Z"), dir = dir)
  expect_no_warning(ogm_exports(dir))
  smap_file(sv_row("x"), name = "Q_Annotated_SV.smap", dir = dir)
  cnv_file(segment(1), name = str_c("Y", TEST_STAMP, "_CNV.txt"), dir = dir)
  aneu_file(name = "A_1_1_2025_1_1_1_Aneuploidy.txt", dir = dir)
  aneu_file(name = "B_1_1_2025_1_1_1_Aneuploidy.txt", dir = dir)
  w <- warning_texts(ogm_exports(dir))
  expect_length(w, 4)
  expect_match(w[1], "^files of one export differ in name, export_name is 'Z'")
  expect_match(w[2], "holds more than one aneuploidy file")
  expect_match(w[3], "^1 export\\(s\\) cannot be read")
  expect_match(w[4], "Q_Annotated_SV.smap: no time stamp")
})
