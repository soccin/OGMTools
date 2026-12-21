# Raw layer: reads the three kinds of Bionano file as written. SPEC
# section 3, R1. Internal; the exported readers are in smap.R, cnv.R and
# aneuploidy.R.

ID_MAX <- 2147483647
NUMBER <- "^[+-]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?$"

# Names the package adds to every kind of file (D38).
ADDED_COLS <- c("file", "smap_version", "pipeline")

# What the readers know about each kind of file.
#   start: start of the column line. In a CNV or an aneuploidy file a tab
#     follows it.
#   required: columns a file must have.
#   numbers: number columns, for the files that declare no types.
#   ids: ID columns that must hold an ID in every row.
#   id: the ID column that must not repeat.
#   standard: standard columns of the tidy table, in order (8.6).
KINDS <- list(
  smap = list(
    start = "#h ",
    required = c(
      "SmapEntryID", "QryContigID", "RefcontigID1", "RefcontigID2",
      "RefStartPos", "RefEndPos", "Confidence", "Type", "LinkID", "SVsize",
      "Orientation", "ISCN", "UCSC_web_link1"
    ),
    ids = c("SmapEntryID", "QryContigID"),
    id = "SmapEntryID",
    standard = c(
      ADDED_COLS, "sv_id", "svtype", "svtype_raw", "build", "chrom1", "pos1",
      "strand1", "chrom2", "pos2", "strand2", "svlen", "confidence", "vaf",
      "ctrl_pct", "genes", "fusion", "link_id", "link_start", "link_end",
      "masked", "low_confidence", "poor_support"
    )
  ),
  cnv = list(
    start = "#Id",
    required = c(
      "Id", "Chromosome", "Start", "End", "Type", "fractionalCopyNumber",
      "CopyNumber", "Confidence"
    ),
    numbers = c(
      "Start", "End", "Width", "Size", "CopyNumber", "fractionalCopyNumber",
      "Confidence", "Mask_overlap_fract", "AlleleFreq", "VAF", "CNFoldChange"
    ),
    ids = "Id",
    id = "Id",
    standard = c(
      "file", "cnv_id", "build", "chrom", "start", "end", "width",
      "direction", "cnf", "tcn", "confidence", "masked"
    )
  ),
  aneuploidy = list(
    start = "#chr",
    required = c("chr", "types", "fractChrLen", "score", "fractCN"),
    numbers = c("fractChrLen", "score", "fractCN"),
    ids = character(),
    id = character(),
    standard = c("file", "build", "chrom", "direction", "frac_chr_len", "cnf")
  )
)

# smap ID columns in which -1 and a missing value are accepted.
OPTIONAL_IDS <- c("RefcontigID1", "RefcontigID2", "LinkID")

# Declared types of the smap columns the package computes with.
SMAP_TYPES <- c(
  SmapEntryID = "int", QryContigID = "int", RefcontigID1 = "int",
  RefcontigID2 = "int", RefStartPos = "int or float",
  RefEndPos = "int or float", Confidence = "int or float", Type = "string",
  LinkID = "int", SVsize = "int or float", Orientation = "string",
  ISCN = "string", UCSC_web_link1 = "string"
)

# Read files of one kind into one table.
read_raw <- function(path, kind) {
  path <- discard(as.character(path), is.na)
  if (length(path) == 0) stop_text("no files to read")
  if (anyDuplicated(path) > 0) {
    file <- path[anyDuplicated(path)]
    stop_text("{file}: named more than once in path")
  }
  tables <- map_plain(path, \(file) read_raw_file(file, kind))
  check_same_types(path, tables)
  list_rbind(tables)
}

# A column that is a number in one file and text in another (ERR-11).
check_same_types <- function(path, tables) {
  types <- map2(path, tables, \(file, table) {
    tibble(file = file, column = names(table), number = map_lgl(table, is.numeric))
  }) |>
    list_rbind() |>
    mutate(mixed = n_distinct(.data$number) > 1, .by = "column") |>
    filter(.data$mixed)
  if (nrow(types) == 0) return(invisible())
  types <- filter(types, .data$column == first(.data$column))
  column <- types$column[1]
  file1 <- types$file[match(TRUE, types$number)]
  file2 <- types$file[match(FALSE, types$number)]
  stop_text("column '{column}' is a number in '{file1}' and text in '{file2}'")
}

# The checks are made in the order of R1. The first that fails stops.
read_raw_file <- function(file, kind) {
  lines <- file_lines(file)
  header <- header_lines(lines)
  at <- column_line(file, header, kind)
  columns <- header[at] |>
    str_remove(if (kind == "smap") "^#h " else "^#") |>
    str_split_1(fixed("\t"))
  smap <- kind == "smap"
  if (smap) types <- smap_types(file, header, columns)
  check_names(file, at, columns, KINDS[[kind]])
  if (smap) {
    check_types(file, type_line(header), columns, types)
    values <- check_class(file, smap_values(header))
  }
  number <- if (smap) types != "string" else columns %in% KINDS[[kind]]$numbers
  cells <- data_cells(file, lines, length(header), columns, number, kind)
  check_unique(file, KINDS[[kind]]$id, cells)
  n <- length(cells[[1]])
  added <- tibble(file = rep(file, n))
  if (smap) added <- mutate(added, smap_version = values$version, pipeline = values$pipeline)
  bind_cols(added, cells, .name_repair = "minimal")
}

# Lines of a file. read_lines() removes a carriage return at a line end.
file_lines <- function(file) {
  readable <- fs::file_exists(file) && !fs::is_dir(file, follow = TRUE) &&
    fs::file_access(file, "read")
  if (!readable) stop_text("{file}: cannot open the file")
  read_lines(file, progress = FALSE)
}

# The lines before the first data line. Empty lines are kept, so that the
# place of a line in the result is its line number.
header_lines <- function(lines) lines[cumall(str_starts(lines, "#") | lines == "")]

type_line <- function(header) which(str_starts(header, fixed("#f ")))

# Line number of the column line (ERR-02, ERR-32).
column_line <- function(file, header, kind) {
  start <- KINDS[[kind]]$start
  if (kind == "smap") {
    at <- which(str_starts(header, fixed(start)))
  } else {
    at <- tail(which(header != ""), 1)
    at <- at[str_starts(header[at], fixed(str_c(start, "\t")))]
  }
  if (length(at) == 0) {
    stop_text("{file}: no column line found (a header line that starts with '{start}')")
  }
  check_one_line(file, at, start)
  at
}

check_one_line <- function(file, at, start) {
  if (length(at) > 1) stop_text("{file}: line {at[2]}: more than one '{start}' line")
}

# Types declared on the `#f` line (ERR-03, ERR-32, ERR-04, ERR-05).
smap_types <- function(file, header, columns) {
  at <- type_line(header)
  if (length(at) == 0) stop_text("{file}: no '#f' line found")
  check_one_line(file, at, "#f ")
  types <- header[at] |> str_remove("^#f ") |> str_split_1(fixed("\t"))
  n <- length(types)
  m <- length(columns)
  if (n != m) {
    stop_text("{file}: the '#f' line has {n} entries and the '#h' line has {m} columns")
  }
  type <- setdiff(types, c("int", "float", "string"))
  if (length(type) > 0) {
    stop_text("{file}: line {at}: unknown column type '{type[1]}' in the '#f' line")
  }
  types
}

# Column names (ERR-06, ERR-33, ERR-07).
check_names <- function(file, at, columns, spec) {
  twice <- columns[duplicated(columns)]
  if (length(twice) > 0) {
    stop_text("{file}: line {at}: column name '{twice[1]}' occurs more than once")
  }
  used <- intersect(columns, c(ADDED_COLS, spec$standard))
  if (length(used) > 0) {
    stop_text("{file}: line {at}: column name '{used[1]}' is used by OGMTools")
  }
  absent <- setdiff(spec$required, columns)
  if (length(absent) > 0) {
    stop_text("{file}: required column(s) missing: {msg_list(absent)}")
  }
}

# Declared types of the columns the package computes with (ERR-34).
check_types <- function(file, at, columns, types) {
  expected <- SMAP_TYPES[columns]
  wrong <- which(!is.na(expected) & !str_detect(expected, str_glue("\\b{types}\\b")))
  if (length(wrong) == 0) return(invisible())
  i <- wrong[1]
  stop_text("{file}: line {at}: column '{columns[i]}' has type '{types[i]}' in the '#f' line, expected {expected[i]}")
}

# Header values of a smap (R1), NA where the header has none.
smap_values <- function(header) {
  line <- \(start) header[str_starts(header, fixed(start))][1]
  version <- "# SMAP File Version:"
  list(
    version = line(version) |> str_remove(fixed(version)) |> str_trim() |> na_if(""),
    pipeline = str_match(line("# VAF:"), '"pipeline":\\s*"([^"]*)"')[, 2],
    job = str_match(line("# Reference Maps From:"), "/jobs/([0-9]+)")[, 2]
  )
}

# File class (R6).
smap_class <- function(version, pipeline) {
  case_when(
    version %in% c("0.91", "0.92") & pipeline == "de novo" ~ "checked",
    version == "0.9" & pipeline == "rvp" ~ "contradicted",
    version == "0.9" & pipeline == "de novo" ~ "not checked",
    .default = "unknown"
  )
}

# Stop on a missing header value or an unknown class (ERR-12, ERR-13).
check_class <- function(file, values) {
  what <- c("'# SMAP File Version:' line", "\"pipeline\" value in a '# VAF:' line")
  absent <- what[is.na(c(values$version, values$pipeline))]
  if (length(absent) > 0) {
    stop_text("{file}: the header has no {absent[1]}. See SPEC section 3, R6.")
  }
  if (smap_class(values$version, values$pipeline) == "unknown") {
    own <- utils::packageVersion("OGMTools")
    stop_text(str_c(
      "{file}: smap version {values$version} (pipeline '{values$pipeline}') ",
      "is not known to OGMTools {own}. The package must be updated and the ",
      "new version checked before this file can be read. See SPEC section 3, R6."
    ))
  }
  values
}

# The data lines as a list of columns (ERR-09, ERR-10, ERR-35).
data_cells <- function(file, lines, n_header, columns, number, kind) {
  m <- length(columns)
  at <- which(seq_along(lines) > n_header & lines != "")
  fields <- str_split(lines[at], fixed("\t"))
  # Lines before the first one with a wrong number of fields.
  full <- match(TRUE, lengths(fields) != m, nomatch = length(at) + 1) - 1
  cells <- matrix(as.character(unlist(fields[seq_len(full)])), ncol = m, byrow = TRUE)
  cells <- map(set_names(seq_len(m), columns), \(j) cells[, j])

  # First bad field by line, then from left to right.
  errors <- pmap(list(cells, columns, number), \(x, column, num) field_errors(x, column, num, kind))
  bad_row <- map_int(errors, \(e) match(TRUE, !is.na(e), nomatch = NA_integer_))
  if (any(!is.na(bad_row))) {
    j <- which.min(bad_row)
    i <- bad_row[j]
    stop_text("{file}: line {at[i]}, column '{columns[j]}': '{cells[[j]][i]}' {errors[[j]][i]}")
  }
  if (full < length(at)) {
    n <- at[full + 1]
    k <- lengths(fields)[full + 1]
    stop_text("{file}: line {n} has {k} fields and the column line has {m}")
  }
  map2(cells, number, \(x, num) {
    x <- replace(x, is_missing(x), NA)
    if (num) as.double(x) else x
  }) |>
    as_tibble(.name_repair = "minimal")
}

is_missing <- function(x) x %in% c("", "-", "NA")

# What is wrong with each field, NA where nothing is.
# SPEC: text such as `abc` in a smap ID column fits both ERR-10 and ERR-35
# (section 12). R1, check 7 names the number check first, so ERR-10 it is.
field_errors <- function(x, column, number, kind) {
  missing <- is_missing(x)
  not_number <- number & !missing & !str_detect(x, NUMBER)
  spec <- KINDS[[kind]]
  bad_id <- if (kind == "cnv" && column %in% spec$ids) {
    !is_id_text(x)
  } else if (kind == "smap" && column %in% c(spec$ids, OPTIONAL_IDS)) {
    value <- as.double(replace(x, missing | not_number, NA))
    !is_id(value) & !(column %in% OPTIONAL_IDS & (missing | value %in% -1))
  } else {
    FALSE
  }
  case_when(
    not_number ~ "is not a number",
    bad_id ~ "is not a valid ID (a whole number from 0 to 2147483647)"
  )
}

# A whole number from 0 to 2147483647 (D33). Never NA.
is_id <- function(x) !is.na(x) & x >= 0 & x <= ID_MAX & x == floor(x)
is_id_text <- function(x) {
  digits <- str_detect(x, "^[0-9]+$") & !is.na(x)
  digits & is_id(as.double(replace(x, !digits, NA)))
}

# An ID that occurs twice in a file (ERR-36). Compared as numbers.
check_unique <- function(file, column, table) {
  for (name in column) {
    id <- as.double(table[[name]])
    twice <- id[duplicated(id)]
    if (length(twice) > 0) {
      values <- msg_list(id[id %in% twice])
      stop_text("{file}: {name} value(s) occur more than once: {values}")
    }
  }
}
