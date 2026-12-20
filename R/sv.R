#' Fusion and gene tables from SV calls
#'
#' Bionano lists the genes a call overlaps and the gene fusions it could
#' create as `;`-separated text. These functions give one row per item.
#'
#' `sv_fusions()` splits `fusion` and adds `gene1` and `gene2`. Bionano
#' joins the two genes with a hyphen, so a pair whose gene names contain a
#' hyphen (`GENE7-AS1-GENE8`) cannot be split reliably; only items with
#' exactly one hyphen are kept.
#'
#' `sv_genes()` splits `genes` into a `gene` column and drops repeats of a
#' gene within a call.
#'
#' @param sv SV calls from [read_smap()].
#' @return `sv` with one row per fusion (`sv_fusions()`) or per gene
#'   (`sv_genes()`). Calls without a fusion or gene are dropped.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' sv <- read_smap(ex$smap)
#' sv_fusions(sv) |> dplyr::select(sv_id, svtype, fusion, gene1, gene2)
#' sv_genes(sv) |> dplyr::count(gene, sort = TRUE)
#' @export
sv_fusions <- function(sv) {
  sv |>
    drop_na(fusion) |>
    separate_longer_delim(fusion, ";") |>
    filter(str_count(fusion, "-") == 1) |>
    separate_wider_delim(fusion, "-", names = c("gene1", "gene2"), cols_remove = FALSE)
}

#' @rdname sv_fusions
#' @export
sv_genes <- function(sv) {
  sv |>
    drop_na(genes) |>
    separate_longer_delim(genes, ";") |>
    rename(gene = genes) |>
    distinct()
}

#' Collapse calls that report the same SV
#'
#' The Rare Variant Analysis pipeline reports one call per assembled
#' contig, so one SV is often listed several times at nearly the same
#' coordinates. `sv_collapse()` keeps one call for each SV.
#'
#' Two calls from the same file report the same SV when they have the same
#' `svtype` and chromosomes, both breakends lie within `window`, and, on
#' one chromosome, the two spans share at least `overlap` of the longer
#' span. Calls linked through a chain of such pairs are one SV. Calls with
#' one breakpoint are never collapsed.
#'
#' @param sv SV calls from [read_smap()].
#' @param window Largest distance in bp between matching breakends.
#' @param overlap Smallest shared fraction of the longer span, from 0 to 1.
#' @return `sv` with one row per SV: the call with the highest
#'   `confidence` (the first call when none has a score), plus `n_calls`,
#'   the number of calls that reported it.
#' @examples
#' ex <- ogm_exports(system.file("extdata", package = "OGMTools"))
#' sv <- read_smap(ex$smap)
#' sv_collapse(sv) |>
#'   dplyr::filter(n_calls > 1) |>
#'   dplyr::select(sv_id, svtype, chrom1, pos1, chrom2, pos2, n_calls)
#' @export
sv_collapse <- function(sv, window = 5e4, overlap = 0.5) {
  key <- sv |> transmute(file, svtype, chrom1, chrom2, pos1, pos2, row = row_number())
  same <- key |>
    inner_join(key, by = c("file", "svtype", "chrom1", "chrom2"),
               suffix = c("_a", "_b"), relationship = "many-to-many") |>
    filter(
      abs(pos1_a - pos1_b) <= window, abs(pos2_a - pos2_b) <= window,
      chrom1 != chrom2 | pmin(pos2_a, pos2_b) - pmax(pos1_a, pos1_b) >=
        overlap * pmax(pos2_a - pos1_a, pos2_b - pos1_b)
    ) |>
    select(row_a, row_b)
  graph <- igraph::graph_from_data_frame(same, directed = FALSE, vertices = select(key, row))
  sv |>
    mutate(cluster = igraph::components(graph)$membership) |>
    mutate(n_calls = n(), .by = cluster) |>
    slice_max(confidence, n = 1, with_ties = FALSE, by = cluster) |>
    select(-cluster)
}
