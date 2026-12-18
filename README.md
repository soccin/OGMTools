# OGMTools

R package for reading and processing Optical genome mapping (OGM) data.

It reads the text exports of Bionano Access into tibbles and provides a
few functions that work on those tibbles.

| Export | Content | Reader |
|---|---|---|
| `*_Annotated_SV.smap` | structural variant calls | `read_smap()` |
| `*_CNV.txt`, `*_Annotated_CNV.txt` | copy number segments | `read_cnv()` |
| `*_Aneuploidy.txt` | whole-chromosome gains and losses | `read_aneuploidy()` |

## Load

```r
devtools::load_all("path/to/OGMTools")   # use from source, no install
devtools::install("path/to/OGMTools")    # or install
```

`IRanges` comes from Bioconductor; the other dependencies are on CRAN.

## Use

```r
library(OGMTools)
library(tidyverse)

# One row per export under a folder: pipeline, export time, job, build
# and the paths of its smap, CNV and aneuploidy files.
ex <- ogm_exports("path/to/ogm")

# Choose one export per sample, here the latest Rare Variant Analysis.
ex <- ex |>
  mutate(sample = fs::path_file(dir)) |>
  filter(pipeline == "Rare Variant Analysis") |>
  slice_max(stamp, by = sample)

# SV calls. The readers skip the NA paths of exports that lack a file.
sv <- read_smap(ex$smap) |>
  left_join(select(ex, sample, file = smap), by = "file")

sv |>
  filter(ctrl_pct == 0, svtype != "INS") |>
  sv_collapse()                       # one row per SV, with n_calls

sv_fusions(sv) |> distinct(sample, gene1, gene2) |> count(gene1, gene2, sort = TRUE)
sv_genes(sv) |> distinct(sample, gene) |> count(gene, sort = TRUE)

# Copy number: segments plus whole-chromosome calls, merged per sample.
cnv <- read_cnv(ex$cnv)
whole <- read_aneuploidy(ex$aneuploidy) |>
  aneuploidy_as_cnv("path/to/genome.fa.fai")

bind_rows(segment = cnv, chromosome = whole, .id = "source") |>
  mutate(sample = fs::path_file(fs::path_dir(file))) |>
  cnv_merge(by = sample)
```

## Functions

Each format has three functions. `read_*_raw()` returns the file as
written: Bionano column names, numbers as doubles, `-` and `NA` as
missing, and a `file` column with the path. `tidy_*()` adds the standard
columns. `read_*()` runs both.

| Function | Result |
|---|---|
| `read_smap()`, `read_smap_raw()`, `tidy_smap()` | SV calls |
| `read_cnv()`, `read_cnv_raw()`, `tidy_cnv()` | copy number segments |
| `read_aneuploidy()`, `read_aneuploidy_raw()`, `tidy_aneuploidy()` | whole-chromosome calls |
| `ogm_exports()` | one row per export under a folder |
| `sv_fusions()`, `sv_genes()` | one row per fusion, or per overlapped gene |
| `sv_collapse()` | one row per SV when a file reports it several times |
| `cnv_merge()` | neighboring segments merged |
| `aneuploidy_as_cnv()` | whole-chromosome calls with `start` and `end` |

Standard columns:

| Table | Columns |
|---|---|
| SV | `file`, `sv_id`, `chrom1`, `pos1`, `strand1`, `chrom2`, `pos2`, `strand2`, `svtype`, `svtype_raw`, `svlen`, `vaf`, `confidence`, `ctrl_pct`, `genes`, `fusion`, `build` |
| CNV | `file`, `chrom`, `start`, `end`, `direction`, `cnf`, `tcn`, `confidence` |
| Aneuploidy | `file`, `chrom`, `direction`, `frac_chr_len`, `cnf`, `score` |

Chromosomes are factors with levels `1` to `22`, `X`, `Y`. The readers do
not guess a sample name; derive it from `file`. See `?read_smap`,
`?read_cnv` and `?read_aneuploidy` for the meaning of each column.

## Code layout

| File | Content |
|---|---|
| `R/bionano.R` | what the export formats share: finding the column name line, types, missing values, chromosome names |
| `R/smap.R`, `R/cnv.R`, `R/aneuploidy.R` | one format each: raw reader, tidy step, wrapper; `cnv_merge()` and `aneuploidy_as_cnv()` sit with their format |
| `R/sv.R` | functions on SV calls |
| `R/exports.R` | export inventory |

## Tests

```r
devtools::test()
```

The files in `inst/extdata` are synthetic. `data-raw/make_extdata.R`
writes them; no coordinate, score or gene name in them comes from a real
sample.
