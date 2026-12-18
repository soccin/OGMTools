#' OGMTools: read and process optical genome mapping data
#'
#' Readers for Bionano Access exports and functions that work on the
#' tables they return.
#'
#' Each file format has three functions: `read_*_raw()` returns the file
#' as written, `tidy_*()` adds the standard columns, and `read_*()` runs
#' both.
#'
#' | Export | Reader |
#' |---|---|
#' | `*_Annotated_SV.smap` | [read_smap()] |
#' | `*_CNV.txt`, `*_Annotated_CNV.txt` | [read_cnv()] |
#' | `*_Aneuploidy.txt` | [read_aneuploidy()] |
#'
#' [ogm_exports()] lists the exports under a folder. [sv_fusions()],
#' [sv_genes()] and [sv_collapse()] work on SV calls; [cnv_merge()] and
#' [aneuploidy_as_cnv()] work on copy number calls.
#'
#' @keywords internal
#' @import dplyr
#' @import stringr
#' @importFrom forcats fct
#' @importFrom fs dir_ls path_dir path_file
#' @importFrom purrr discard list_rbind map map_chr set_names
#' @importFrom readr cols_only read_file read_lines read_tsv
#' @importFrom tibble deframe
#' @importFrom tidyr drop_na pivot_wider separate_longer_delim
#' @importFrom tidyr separate_wider_delim
"_PACKAGE"

# Column names used in dplyr expressions.
utils::globalVariables(c(
  # smap
  "ISCN", "Orientation", "RefEndPos", "RefStartPos", "RefcontigID1",
  "RefcontigID2", "SVsize", "build", "chrom1", "chrom2", "cluster",
  "confidence", "ctrl_pct", "fusion", "genes", "pos1", "pos1_a", "pos1_b",
  "pos2", "pos2_a", "pos2_b", "row_a", "row_b", "side", "strand1", "strand2",
  "sv_id", "svlen", "svtype", "svtype_raw", "swap", "vaf",
  # cnv and aneuploidy
  "Chromosome", "Confidence", "CopyNumber", "End", "Start", "Type", "chr",
  "chrom", "direction", "end", "fractCN", "fractChrLen",
  "fractionalCopyNumber", "start", "types", "width",
  # exports
  "aneuploidy", "cnv", "export", "header", "job_id", "kind", "pipeline",
  "smap", "stamp"
))
