# What the Bionano Access text exports have in common. Internal: the
# format-specific files (smap.R, cnv.R, aneuploidy.R) build on these.
#
# Every export is a tab-separated table. Lines starting with `#` come
# first; one of them holds the column names. The smap also declares its
# column types on a `#f` line. Chromosomes are numbered 1 to 24.

CHROMS <- c(1:22, "X", "Y")

# Text columns of the CNV and aneuploidy tables, which have no type line.
# Every other column of those tables is a number.
TEXT_COLS <- c("Type", "types", "Algorithm", "OverlapGenes",
               "NearestNonOverlapGene", "UCSC_web_link1", "ISCN")

# File name ending of an export. The export time stamp comes before it.
EXPORT_SUFFIX <- "_(Annotated_SV\\.smap|(Annotated_)?CNV\\.txt|Aneuploidy\\.txt)$"

# Read Bionano tables into one tibble, with the path in `file`.
#
# path: files of one format. NA entries are skipped, because
#   ogm_exports() uses NA for a file an export does not have.
# header: regex that matches the start of the column name line and
#   nothing of the first column name.
read_bionano <- function(path, header) {
  path <- discard(as.character(path), is.na)
  if (length(path) == 0) stop("no files to read", call. = FALSE)
  map(set_names(path), \(f) read_bionano_file(f, header)) |>
    list_rbind(names_to = "file")
}

# One file. Numeric columns are doubles, text columns character. A file
# with no data lines gives zero rows with the same columns and types.
# Only whole lines starting with `#` are comments; a `#` inside a field
# is data, which is why read_tsv(comment = "#") is not used.
read_bionano_file <- function(path, header) {
  lines <- read_lines(path, progress = FALSE)
  hash <- str_starts(lines, "#")
  fields <- \(tag) str_split_1(str_remove(str_subset(lines[hash], tag), tag), "\t")
  if (!any(str_detect(lines[hash], header))) {
    stop(str_glue("{path}: no column name line found"), call. = FALSE)
  }
  col_names <- fields(header)
  text <- if (any(str_starts(lines, "#f "))) fields("^#f ") == "string" else col_names %in% TEXT_COLS
  read_tsv(I(lines[!hash]), col_names = col_names,
           col_types = str_flatten(if_else(text, "c", "d")),
           na = c("", "NA", "-"), quote = "", progress = FALSE)
}

# Bionano chromosome number to a factor with levels 1 to 22, X, Y. Any
# other number (-1 marks "no second breakpoint") is missing.
bionano_chrom <- function(id) fct(CHROMS[match(id, 1:24)], CHROMS)

# Bionano position or size to an integer; -1 marks "none".
bionano_int <- function(x) as.integer(round(na_if(x, -1)))
