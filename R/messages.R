# Errors and warnings. SPEC section 12 lists every message of the package
# with its text. Internal.
#
# Functions that can warn have an internal version that returns
# list(table, notes) and gives no warning. `notes` has one row per
# warning. The exported function gives the warnings after its work, in
# the order of section 12.

# Stop with a text of section 12. `text` is a glue template.
stop_text <- function(text, env = parent.frame()) {
  stop(str_glue(text, .envir = env), call. = FALSE)
}

# Numbers as text without exponent: 100000, not 1e+05.
number_text <- function(x) {
  out <- str_trim(formatC(as.double(x), digits = 15, format = "fg"))
  if_else(is.na(x), NA_character_, out)
}

# A list in a message: each entry once, at most 5.
msg_list <- function(x) {
  x <- if (is.numeric(x)) number_text(x) else as.character(x)
  x <- str_replace_na(unique(x))
  str_flatten(c(head(x, 5), if (length(x) > 5) "..."), ", ")
}

# The warnings of one check: one row per file with a row in `hit`.
# text: function(file, rows) that returns the text; `rows` are the row
#   numbers of the hits in that file.
# col: place of the column in the file, for checks made per column.
note_rows <- function(file, hit, id, text, col = 0L) {
  rows <- which(hit)
  files <- unique(file[rows])
  texts <- map_chr(files, \(f) as.character(text(f, rows[file[rows] == f])))
  n <- length(files)
  tibble(file = files, id = rep(id, n), col = rep(col, n), text = texts)
}

# Warnings in the order of section 12: file, ID, column.
sort_notes <- function(notes, files) {
  arrange(notes, match(.data$file, files), .data$id, .data$col)
}

give_warnings <- function(notes) {
  for (text in notes$text) warning(text, call. = FALSE)
}

# Return the table of list(table, notes) and give its warnings.
finish <- function(result) {
  give_warnings(result$notes)
  result$table
}

# map() without the "In index: 1" text that purrr puts around an error.
# The texts of section 12 are binding, so the original error is raised.
map_plain <- function(.x, .f) {
  withCallingHandlers(
    map(.x, .f),
    purrr_error_indexed = \(e) rlang::cnd_signal(e$parent)
  )
}
