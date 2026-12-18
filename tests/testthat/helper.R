library(dplyr, warn.conflicts = FALSE)

# Paths of the synthetic exports in inst/extdata.
extdata <- function(...) system.file("extdata", ..., package = "OGMTools", mustWork = TRUE)

demo1 <- function(suffix) {
  mid <- if (suffix == "CNV.txt") "___" else "_-_"
  extdata("DEMO1", stringr::str_c("DEMO1", mid, "Rare_Variant_Analysis_1_15_2030_9_5_7_", suffix))
}

demo2 <- function(suffix) {
  extdata("DEMO2", stringr::str_c("DEMO2_-_Guided_Assembly_2_3_2030_16_40_12_", suffix))
}

# A new empty folder inside the R session's temporary folder.
temp_dir <- function() fs::dir_create(fs::file_temp("ogmtools"))
