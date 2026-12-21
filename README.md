# OGMTools

R package that turns the text exports of Bionano Access (optical genome
mapping, OGM) into two tables: one row per structural variant event and
one row per copy number segment.

| File | Content | Reader |
|---|---|---|
| `*_Annotated_SV.smap` | structural variant calls | `read_smap()` |
| `*_CNV.txt`, `*_Annotated_CNV.txt` | copy number segments | `read_cnv()` |
| `*_Aneuploidy.txt` | whole-chromosome gains and losses | `read_aneuploidy()` |

## Load

```r
devtools::load_all("path/to/OGMTools")   # use from source, no install
devtools::install("path/to/OGMTools")    # or install
```

All dependencies are on CRAN.

## Use

```r
library(OGMTools)
library(tidyverse)

# One row per export under a folder.
ex <- ogm_exports("path/to/ogm")

# Look at these before you use the tables.
filter(ex, !is.na(problem))   # a file cannot be read
filter(ex, !names_agree)      # the files may not belong to one job

ex <- filter(ex, is.na(problem))

events <- ogm_events(ex)      # one row per SV event
segments <- ogm_segments(ex)  # one row per copy number segment

# The package derives no sample name. Join your own table; export_name and
# stamp together identify an export.
events <- left_join(events, samples, by = c("export_name", "stamp"))

# Merge neighboring CNV segments of the same direction.
segments |>
  filter(source == "cnv") |>
  cnv_merge(by = c(export_name, stamp))
```

`ogm_exports()` stops when two exports have the same `export_name` and
`stamp`. Move the files into one folder, or give a narrower `path`.

## Functions

| Function | Result |
|---|---|
| `ogm_exports()` | one row per export: files, build, job, problems |
| `ogm_events()` | one row per SV event |
| `ogm_segments()` | one row per copy number segment |
| `cnv_merge()` | neighboring segments merged |
| `read_smap()`, `read_cnv()`, `read_aneuploidy()` | tidy tables: the standard columns in front of the raw columns |
| `read_smap_raw()`, `read_cnv_raw()`, `read_aneuploidy_raw()` | the files as written |
| `tidy_smap()`, `tidy_cnv()`, `tidy_aneuploidy()` | tidy tables from raw tables |

What to know before you use the tables:

- A value that the documented rules do not determine is `NA`. The strands
  of all translocations in smap 0.9 files are `NA` for this reason.
- `strand1` and `strand2` are `+` when the junction carries the reference
  below the position and `-` when it carries it above.
- Every table with positions has a `build` column. The package does not
  lift positions over.
- For `INS` and `DEL` events the positions are the labels on both sides of
  the event, not its breakpoints.
- An event is a group of calls at identical positions. One variant can be
  more than one event.
- The package filters no SV call. The flags `masked`, `low_confidence` and
  `poor_support` reproduce the filters of Bionano's VCF converter.
- An aneuploidy segment and CNV segments can cover the same bases. Use the
  `source` column to take one of the two.
- A damaged file, or a smap version the package does not know, is an error.

The help pages define every column.

## Code layout

| File | Content |
|---|---|
| `R/raw.R` | reading and checking the three kinds of file |
| `R/tidy.R` | what the tidy functions share: chromosomes, rounding, build |
| `R/smap.R`, `R/cnv.R`, `R/aneuploidy.R` | one kind of file each; `cnv_merge()` is in `R/cnv.R` |
| `R/exports.R` | inventory of the exports |
| `R/events.R`, `R/segments.R` | the two output tables |
| `R/messages.R` | how errors and warnings are raised |

IDs in the comments, such as `EV1` or `D33`, are those of the
specification of the package.

## Tests

```r
devtools::test()
```

The files in `inst/extdata` are synthetic. `data-raw/make_extdata.R`
writes them; no coordinate, score or gene name in them comes from a real
sample.
