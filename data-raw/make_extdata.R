# Writes the synthetic Bionano Access exports in inst/extdata.
# Run from the package root: Rscript data-raw/make_extdata.R
#
# Nothing here comes from a real sample. Coordinates, scores and gene
# names are made up, and the ISCN strings are simplified. Only the file
# layout (comment lines, column names, number formats, the `-` and -1
# markers) follows Bionano Access.

suppressPackageStartupMessages(library(tidyverse))

OUT <- "inst/extdata"

flt <- \(x) if_else(x == round(x), sprintf("%.1f", x), as.character(x))
int <- \(x) sprintf("%d", as.integer(round(x)))

write_export <- function(table, comments, path) {
  fs::dir_create(fs::path_dir(path))
  write_lines(comments, path)
  write_tsv(table, path, append = TRUE, col_names = FALSE, quote = "none", escape = "none")
}

# ---- SV calls (smap) -------------------------------------------------

# Column types as declared on the smap `#f` line.
SMAP_TYPES <- c(
  SmapEntryID = "int", QryContigID = "int", RefcontigID1 = "int",
  RefcontigID2 = "int", QryStartPos = "float", QryEndPos = "float",
  RefStartPos = "float", RefEndPos = "float", Confidence = "float",
  Type = "string", XmapID1 = "int", XmapID2 = "int", LinkID = "int",
  QryStartIdx = "int", QryEndIdx = "int", RefStartIdx = "int",
  RefEndIdx = "int", Zygosity = "string", Genotype = "int",
  GenotypeGroup = "int", RawConfidence = "float",
  RawConfidenceLeft = "float", RawConfidenceRight = "float",
  RawConfidenceCenter = "float", SVsize = "float", SVfreq = "float",
  Orientation = "string", VAF = "float", Sample = "string",
  Algorithm = "string", Size = "int",
  "Present_in_%_of_BNG_control_samples" = "float",
  "Present_in_%_of_BNG_control_samples_with_the_same_enzyme" = "float",
  "%_of_BNG_control_sample_with_homozygous_SV" = "float",
  "%_of_BNG_control_sample_with_heterozygous_SV" = "float",
  "%_of_AFR_BNG_control_sample_with_SV" = "float",
  "%_of_AMR_BNG_control_sample_with_SV" = "float",
  "%_of_EUR_BNG_control_sample_with_SV" = "float",
  "%_of_EAS_BNG_control_sample_with_SV" = "float",
  "%_of_SAS_BNG_control_sample_with_SV" = "float",
  "%_of_unknown_BNG_control_sample_with_SV" = "float",
  Fail_assembly_chimeric_score = "string", num_overlap_DGV_calls = "int",
  OverlapGenes = "string", NearestNonOverlapGene = "string",
  NearestNonOverlapGeneDistance = "float", PutativeGeneFusion = "string",
  Found_in_self_molecules = "string", Self_molecule_count = "int",
  UCSC_web_link1 = "string", UCSC_web_link2 = "string", ISCN = "string"
)

# Rare Variant Analysis exports lack these three columns.
DENOVO_ONLY <- c("Zygosity", "Genotype", "GenotypeGroup")

smap_comments <- function(types, version, job, pipeline_name, pipeline) {
  jobdir <- str_glue("/home/bionano/access/local/jobs/{job}/output/data/annotation")
  c(
    str_glue("# SMAP File Version:\t{version}"),
    str_glue("# Reference Maps From:\t{jobdir}/EXP_REFINEFINAL1_r.cmap"),
    str_glue("# Query Maps From:\t{jobdir}/EXP_REFINEFINAL1_q.cmap"),
    str_glue("# Xmap Entries From:\t{jobdir}/EXP_REFINEFINAL1.xmap"),
    str_glue('# Confidence scores: {{"translocations_score": {{"pipeline_name": "{pipeline_name}", "model_version": "0.5.2"}}, "inversions_score": {{"pipeline_name": "{pipeline_name}", "model_version": "0.5.0"}}}}'),
    str_glue('# VAF: {{"algorithm for non duplications": "BetaPriorBayesian", "version": "1.0", "algorithm for duplications": "CoverageRatio", "pipeline": "{pipeline}"}}'),
    str_c("#h ", str_flatten(names(types), "\t")),
    str_c("#f ", str_flatten(types, "\t"))
  )
}

# calls: one row per SV call with the fields that matter to the readers;
# every other smap column gets a plausible constant. A call with c2 = -1
# has one breakpoint, and Access writes `-` or -1 in most of its fields.
smap_table <- function(calls, sample, build, db) {
  link <- \(chrom, pos) {
    name <- c(1:22, "X", "Y")[pmax(chrom, 1)]
    as.character(str_glue("http://genome.ucsc.edu/cgi-bin/hgTracks?db={db}&position=chr{name}:{int(pos)}-{int(pos)}"))
  }
  calls |>
    mutate(
      one = c2 == -1,
      tra = str_detect(type, "translocation"),
      ctrl_pct = if_else(one, "-1.0", flt(ctrl)),
      zero_pct = if_else(one, "-1.0", "0.0")
    ) |>
    transmute(
      SmapEntryID = int(id), QryContigID = int(1000 + id),
      RefcontigID1 = int(c1), RefcontigID2 = int(c2),
      QryStartPos = flt(10000.5 * id), QryEndPos = if_else(one, "-1.0", flt(10000.5 * id + 25000)),
      RefStartPos = flt(p1), RefEndPos = flt(p2),
      Confidence = flt(conf), Type = type,
      XmapID1 = int(id), XmapID2 = if_else(one, "-1", int(id + tra)),
      LinkID = int(link_id),
      QryStartIdx = int(10 + id), QryEndIdx = if_else(one, "-1", int(12 + id)),
      RefStartIdx = int(100 * id), RefEndIdx = if_else(one, "-1", int(100 * id + 3)),
      Zygosity = zygosity, Genotype = if_else(zygosity == "homozygous", "1", "2"),
      GenotypeGroup = "-1",
      RawConfidence = "-1.0", RawConfidenceLeft = if_else(one, "-1.0", "45.5"),
      RawConfidenceRight = if_else(one, "-1.0", "38.25"), RawConfidenceCenter = "-1.0",
      SVsize = flt(size), SVfreq = flt(vaf), Orientation = orient, VAF = flt(vaf),
      Sample = if_else(one, "-", sample),
      Algorithm = if_else(one, "-", "assembly_comparison"),
      Size = if_else(one | tra, "-1", int(size)),
      "Present_in_%_of_BNG_control_samples" = ctrl_pct,
      "Present_in_%_of_BNG_control_samples_with_the_same_enzyme" = ctrl_pct,
      "%_of_BNG_control_sample_with_homozygous_SV" = zero_pct,
      "%_of_BNG_control_sample_with_heterozygous_SV" = ctrl_pct,
      "%_of_AFR_BNG_control_sample_with_SV" = zero_pct,
      "%_of_AMR_BNG_control_sample_with_SV" = zero_pct,
      "%_of_EUR_BNG_control_sample_with_SV" = ctrl_pct,
      "%_of_EAS_BNG_control_sample_with_SV" = zero_pct,
      "%_of_SAS_BNG_control_sample_with_SV" = zero_pct,
      "%_of_unknown_BNG_control_sample_with_SV" = zero_pct,
      Fail_assembly_chimeric_score = case_when(one ~ "-", tra ~ "pass", TRUE ~ "not_applicable"),
      num_overlap_DGV_calls = if_else(one, "-1", "0"),
      OverlapGenes = genes, NearestNonOverlapGene = if_else(one, "-", "GENEZ"),
      NearestNonOverlapGeneDistance = if_else(one, "-1.0", "1500.0"),
      PutativeGeneFusion = fusion,
      Found_in_self_molecules = if_else(one, "-", "yes"),
      Self_molecule_count = if_else(one, "-1", int(20 + id)),
      UCSC_web_link1 = if_else(one, "-", link(c1, p1)),
      UCSC_web_link2 = if_else(tra, link(c2, p2), "-"),
      ISCN = as.character(str_glue("ogm[{build}] {iscn}"))
    )
}

# id, type, c1, p1, c2, p2: SmapEntryID, Type and the two breakends as
#   written (RefcontigID1, RefStartPos, RefcontigID2, RefEndPos).
# Calls 1 to 3 report one deletion three times; call 4 shares only its
# first breakpoint. Calls 5 and 6 are near each other but do not overlap.
# Calls 15 and 17 report one translocation twice. Calls 16 and 18 are
# written with the higher breakend first.
rvp_calls <- tribble(
  ~id, ~type,                    ~c1, ~p1,         ~c2, ~p2,         ~conf, ~size,    ~orient, ~vaf,  ~ctrl, ~link_id, ~genes,              ~fusion,
  1,   "deletion",               1,   1000000,     1,   1050000,     0.99,  48500.5,  "NA",    0.45,  0,     -1,       "GENEA;GENEB;GENEA", "-",
  2,   "deletion",               1,   1000500,     1,   1050400,     0.9,   48400.2,  "NA",    0.4,   0,     -1,       "GENEA;GENEB",       "-",
  3,   "deletion",               1,   1001000,     1,   1049000,     0.95,  46900,    "NA",    0.42,  0,     -1,       "GENEA;GENEB",       "-",
  4,   "deletion",               1,   1040000,     1,   2000000,     0.97,  955000.7, "NA",    0.2,   0,     -1,       "GENEB;GENEC",       "-",
  5,   "deletion",               2,   5000000,     2,   5010000,     0.99,  8200.3,   "NA",    0.5,   1.1,   -1,       "-",                 "-",
  6,   "deletion",               2,   5020000,     2,   5030000,     0.99,  7900.9,   "NA",    0.48,  1.1,   -1,       "-",                 "-",
  7,   "insertion",              3,   10000000,    3,   10004000,    0.99,  3800.5,   "NA",    0.3,   12.5,  -1,       "GENED",             "-",
  8,   "duplication",            4,   20000000,    4,   20300000,    0.99,  300000,   "NA",    0.25,  0,     -1,       "GENEE;GENEF",       "-",
  9,   "duplication_split",      4,   40000000,    4,   40120000,    0.98,  120000,   "NA",    0.22,  0,     -1,       "GENEG",             "-",
  10,  "duplication_inverted",   5,   15000000,    5,   15080000,    0.97,  80000,    "NA",    0.18,  0,     -1,       "-",                 "-",
  11,  "inversion",              6,   30000000,    6,   31000000,    0.85,  1000000,  "NA",    0.35,  0,     12,       "GENEH",             "-",
  12,  "inversion_partial",      6,   31000000,    -1,  -1,          0.85,  1000000,  "NA",    0.01,  -1,    11,       "-",                 "-",
  13,  "inversion_paired",       7,   50000000,    7,   50600000,    0.8,   600000,   "NA",    0.3,   0,     -1,       "GENEI;GENEJ",       "-",
  14,  "deletion_nbase",         8,   43000000,    8,   47000000,    0.99,  3900000,  "NA",    0.5,   100,   -1,       "-",                 "-",
  15,  "translocation_interchr", 9,   130000000.5, 22,  23000000,    0.92,  -1,       "+/-",   0.3,   0,     -1,       "GENEK;GENEL",       "GENEK-GENEL",
  16,  "translocation_interchr", 14,  100000000,   11,  69000000,    0.88,  -1,       "-/+",   0.28,  0,     -1,       "GENEM;GENEN",       "GENEM-GENEN;GENE7-AS1-GENE8",
  17,  "translocation_interchr", 9,   130001200,   22,  23001800,    0.6,   -1,       "+/-",   0.05,  0,     -1,       "GENEK;GENEL",       "GENEK-GENEL",
  18,  "translocation_intrachr", 12,  60000000,    12,  20000000,    0.75,  -1,       "+/-",   0.15,  0,     -1,       "GENEO",             "GENEO-GENEP;GENEO-GENEQ",
  19,  "translocation_interchr", 23,  70000000,    24,  15000000,    0.7,   -1,       "-/-",   0.1,   0,     -1,       "-",                 "-"
) |>
  mutate(
    zygosity = "unknown",
    iscn = str_glue("{type}({c1})({int(p1)}_{int(p2)})")
  )

denovo_calls <- tribble(
  ~id, ~type,                    ~c1, ~p1,      ~c2, ~p2,      ~conf, ~size,   ~orient, ~vaf,  ~ctrl, ~link_id, ~genes,        ~fusion,        ~zygosity,
  1,   "insertion",              1,   2500000,  1,   2520000,  0.99,  3799.9,  "NA",    0.16,  1.1,   -1,       "-",           "-",            "heterozygous",
  2,   "deletion",               1,   24000000, 1,   24250000, 0.99,  212749.4, "NA",   0.49,  0,     -1,       "GENER;GENES", "-",            "heterozygous",
  3,   "deletion",               9,   21000000, 9,   22500000, 0.99,  1480000, "NA",    1,     0,     -1,       "GENET",       "-",            "homozygous",
  4,   "inversion",              16,  15500000, 16,  16400000, 0.7,   900000,  "NA",    0.4,   35.2,  -1,       "-",           "-",            "unknown",
  5,   "translocation_interchr", 6,   90000000, 8,   128000000, 0.95, -1,      "+/+",   0.33,  0,     -1,       "GENEU;GENEV", "GENEU-GENEV",  "unknown"
) |>
  mutate(iscn = str_glue("{type}({c1})({int(p1)}_{int(p2)})"))

rvp_types <- SMAP_TYPES[setdiff(names(SMAP_TYPES), DENOVO_ONLY)]

smap_table(rvp_calls, "DEMO1___Rare_Variant_Analysis", "GRCh37", "hg19") |>
  select(all_of(names(rvp_types))) |>
  write_export(
    smap_comments(rvp_types, "0.9", 101, "rvp", "rvp"),
    fs::path(OUT, "DEMO1", "DEMO1_-_Rare_Variant_Analysis_1_15_2030_9_5_7_Annotated_SV.smap")
  )

smap_table(denovo_calls, "DEMO2___Guided_Assembly", "GRCh38", "hg38") |>
  select(all_of(names(SMAP_TYPES))) |>
  write_export(
    smap_comments(SMAP_TYPES, "0.91", 202, "denovo", "de novo"),
    fs::path(OUT, "DEMO2", "DEMO2_-_Guided_Assembly_2_3_2030_16_40_12_Annotated_SV.smap")
  )

# ---- CNV segments ----------------------------------------------------

CNV_VERSION <- "# Version: 0000000000000000000000000000000000000000; installed on 2030-01-01 00:00:00"

# Segments 3 and 4 are 300 kb apart; segment 7 is 25 Mb further on.
cnv <- tribble(
  ~Id, ~Chromosome, ~Start,    ~End,      ~Type,  ~fractionalCopyNumber, ~CopyNumber, ~Confidence,
  3,   5,           10000000,  12000000,  "gain", 2.8,                   3,           0.999,
  4,   5,           12300001,  15000000,  "gain", 3.05,                  3,           0.9987,
  7,   5,           40000000,  42000000,  "gain", 2.6,                   3,           0.995,
  9,   9,           20000000,  21500000,  "loss", 1.1,                   1,           1,
  12,  17,          37000000,  38200000,  "gain", 12.6,                  13,          1,
  15,  23,          100000000, 104000000, "loss", 1.02,                  1,           0.99
) |>
  mutate(
    size = int(End - Start + 1), frac = as.character(abs(fractionalCopyNumber - 2) / 2),
    across(c(Id, Chromosome, Start, End, CopyNumber), int),
    across(c(fractionalCopyNumber, Confidence), as.character)
  )

# The bare CNV file of DEMO1 is named with `___` where its smap has `_-_`,
# as some Access exports are.
cnv |>
  transmute(Id, Chromosome, Start, End, Width = size, Type, fractionalCopyNumber,
            CopyNumber, Confidence, AlleleFreq = frac, Mask_overlap_fract = "0",
            Algorithm = "Region-based") |>
  write_export(
    c("# CNV pipeline calls", CNV_VERSION,
      "#Id\tChromosome\tStart\tEnd\tWidth\tType\tfractionalCopyNumber\tCopyNumber\tConfidence\tAlleleFreq\tMask_overlap_fract\tAlgorithm"),
    fs::path(OUT, "DEMO1", "DEMO1___Rare_Variant_Analysis_1_15_2030_9_5_7_CNV.txt")
  )

cnv |>
  filter(Id %in% c("9", "12")) |>
  transmute(
    Id, Chromosome, Start, End, Size = size, Type, fractionalCopyNumber,
    CopyNumber, Confidence, CNFoldChange = frac, Mask_overlap_fract = "0.0",
    Algorithm = "Region-based",
    OverlapGenes = c("GENET;GENEW", "GENEX"), NearestNonOverlapGene = c("GENEY", "-"),
    NearestNonOverlapGeneDistance = c("8739.0", "-1.0"),
    num_overlap_DGV_calls = c("12.0", "0.0"),
    UCSC_web_link1 = as.character(str_glue("http://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr{Chromosome}:{Start}-{End}")),
    ISCN = as.character(str_glue("ogm[GRCh38] {Type}({Chromosome})({Start}_{End})"))
  ) |>
  write_export(
    c("# CNV pipeline calls", CNV_VERSION,
      "# annotation_source=Bionano Solve 3.8.2 CNV annotation pipeline",
      "# command=run_cnv_annotation.py /home/bionano/access/local/jobs/202/output/contigs/annotation/cnv_partition_0/inputs/vap_params.txt",
      "# species=human_hg38",
      "#Id\tChromosome\tStart\tEnd\tSize\tType\tfractionalCopyNumber\tCopyNumber\tConfidence\tCNFoldChange\tMask_overlap_fract\tAlgorithm\tOverlapGenes\tNearestNonOverlapGene\tNearestNonOverlapGeneDistance\tnum_overlap_DGV_calls\tUCSC_web_link1\tISCN"),
    fs::path(OUT, "DEMO2", "DEMO2_-_Guided_Assembly_2_3_2030_16_40_12_Annotated_CNV.txt")
  )

# ---- Aneuploidy calls --------------------------------------------------

ANEUPLOIDY_COMMENTS <- c("# CNV pipeline chromosome aneuploidy calling results", CNV_VERSION,
                         "#chr\ttypes\tfractChrLen\tscore\tfractCN")

tribble(
  ~chr, ~types, ~fractChrLen, ~score,   ~fractCN,
  "8",  "gain", "1",          "1",      "2.95",
  "21", "gain", "0.82",       "0.0021", "2.03",
  "23", "loss", "0.994",      "0.87",   "1.1"
) |>
  write_export(
    ANEUPLOIDY_COMMENTS,
    fs::path(OUT, "DEMO1", "DEMO1_-_Rare_Variant_Analysis_1_15_2030_9_5_7_Aneuploidy.txt")
  )

# DEMO2 has no aneuploidy calls: the file holds the comment lines only.
write_lines(
  ANEUPLOIDY_COMMENTS,
  fs::path(OUT, "DEMO2", "DEMO2_-_Guided_Assembly_2_3_2030_16_40_12_Aneuploidy.txt")
)

# ---- Chromosome lengths ------------------------------------------------

# FASTA index of GRCh37 with UCSC names: name, length, offset, bases per
# line, bytes per line. Offsets assume 60 bases per line.
tibble(
  name = str_c("chr", c(1:22, "X", "Y")),
  len = c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
          159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
          115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
          59128983, 63025520, 48129895, 51304566, 155270560, 59373566)
) |>
  mutate(
    offset = cumsum(str_length(name) + 2) + lag(cumsum(len + ceiling(len / 60)), default = 0),
    across(c(len, offset), \(x) sprintf("%.0f", x)),
    linebases = "60", linewidth = "61"
  ) |>
  write_tsv(fs::path(OUT, "GRCh37.fa.fai"), col_names = FALSE)
