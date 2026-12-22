# Thu Oct 22 10:21:40 2026 ------------------------------
# ENA submission files for the raw 16S reads (full run AHWAP, 352 samples) ----
# Builds what the submitter needs for the Webin portal and Webin-CLI
# (step-by-step guide in docs/ena_submission.md):
#  1. samples_ERC000025.tsv: one row per sample, checklist "GSC MIxS
#     miscellaneous natural or artificial environment" (ERC000025), to fill
#     the sample spreadsheet downloaded from the Webin portal.
#  2. manifests/<alias>.txt: one Webin-CLI read manifest per sample, with
#     both FASTQ files.
#  3. file_md5.tsv: MD5 of every FASTQ, checked against the run checksums.
# Fields marked TO_CONFIRM in the settings below must be checked before
# submission (they are not in the project records).
# Usage: Rscript analysis/34_ena_prepare.R <study accession, e.g. PRJEB12345>
# Outputs: data/derived/ena/ (not in git).

suppressPackageStartupMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1) args[1] else "STUDY_ACCESSION"
raw_dir <- "data/raw/miseq_2015_AHWAP"
out <- "data/derived/ena"
dir.create(file.path(out, "manifests"), recursive = TRUE, showWarnings = FALSE)

# Settings -------------------------------------------------------------------
settings <- list(
  tax_id = "1169740",                       # aquatic metagenome (ENA taxonomy)
  scientific_name = "aquatic metagenome",
  project_name = "Japan protist microcosm bacteria (Livingston et al. 2017 experiment)",
  # Week 6, counted from the start of the experiment (2013-06-24, week 0; end on
  # 2013-08-08), from K. Fukumori's records (2026-12-22). Range: the landscapes
  # were started on different days within one week.
  collection_date = "2013-08-05/2013-08-08",
  country = "Japan",
  latitude = "36.0501",                     # NIES, Tsukuba (Google Maps pin of NIES, given by DBP on 2026-12-20)
  longitude = "140.1195",
  # ENVO terms checked in OLS4 on 2026-12-20; broad and local context agreed by DBP.
  broad_env = "laboratory environment [ENVO:01001405]",
  local_env = "microcosm [ENVO:01000621]",
  # The medium was protozoan pellet medium (a freshwater culture medium). ENVO has no
  # "culture medium" material class (only cell-culture terms), so fresh water is the
  # closest environmental material.
  env_medium = "fresh water [ENVO:00002011]",
  instrument = "Illumina MiSeq",
  insert_size = "465"                       # amplicon length with primers
)

# Samples and files -----------------------------------------------------------
fq <- list.files(raw_dir, "_R[12]_001\\.fastq\\.gz$", recursive = TRUE, full.names = TRUE)
r1 <- fq[grepl("_R1_001", fq)]
files <- tibble(r1 = r1, r2 = fq[match(sub("_R1_001", "_R2_001", basename(r1)), basename(fq))]) |>
  mutate(alias = toupper(sub("^Sample_([^_]+)_.*", "\\1", basename(r1)))) |>
  arrange(alias)
stopifnot(nrow(files) == 352, !anyDuplicated(files$alias), all(file.exists(files$r2)))

meta <- read_csv("data/derived/samples.csv", show_col_types = FALSE) |>
  mutate(alias = sub("^Sample_", "", sub("\\.merged$", "", sample_id))) |>
  select(alias, land_id, x, y, resource, didinium_jae, paramecium, colpidium)
smp <- files |> left_join(meta, by = "alias")
stopifnot(!anyNA(smp$land_id))

# Checksums against the run's checksums.md5.
run_md5 <- read_table(file.path(raw_dir, "checksums.md5"), col_names = c("md5", "path"), show_col_types = FALSE) |>
  mutate(file = basename(path))
md5 <- tibble(file = basename(c(files$r1, files$r2)), path = c(files$r1, files$r2)) |>
  mutate(md5 = unname(tools::md5sum(path))) |>
  left_join(select(run_md5, file, md5_run = md5), by = "file")
stopifnot(all(md5$md5 == md5$md5_run))
write_tsv(select(md5, file, md5), file.path(out, "file_md5.tsv"))

# 1. Sample sheet (column names as in the ENA checklist ERC000025).
sheet <- smp |>
  transmute(
    sample_alias = alias,
    tax_id = settings$tax_id,
    scientific_name = settings$scientific_name,
    sample_title = sprintf("Microcosm patch %s, landscape %s, lattice cell (%d, %d)", alias, land_id, x, y),
    sample_description = sprintf("Week-6 bacterial community of a protist microcosm patch; resource %s; Didinium %s; Paramecium %d, Colpidium %d individuals (week 6)",
                                 resource, ifelse(didinium_jae, "present", "absent"), paramecium, colpidium),
    `project name` = settings$project_name,
    `collection date` = settings$collection_date,
    `geographic location (latitude)` = settings$latitude,
    `geographic location (longitude)` = settings$longitude,
    `geographic location (country and/or sea)` = settings$country,
    `broad-scale environmental context` = settings$broad_env,
    `local environmental context` = settings$local_env,
    `environmental medium` = settings$env_medium,
    `target gene` = "16S rRNA",
    `target subfragment` = "V3-V4"
  )
write_tsv(sheet, file.path(out, "samples_ERC000025.tsv"))

# 2. Webin-CLI read manifests (sample given by alias; replace by the ERS
# accessions if preferred). Libraries that yielded no reads (empty FASTQ, found
# by the Webin-CLI validation of 2026-12-20: six H3 patches) cannot be deposited
# as runs: they get no manifest, stay registered as samples only, and are
# listed in no_reads.tsv.
files <- files |>
  mutate(has_reads = map_lgl(r1, \(f) length(readLines(gzfile(f), n = 1)) > 0))
empty <- filter(files, !has_reads)
write_tsv(select(empty, alias, r1, r2), file.path(out, "no_reads.tsv"))
file.remove(file.path(out, "manifests", paste0(empty$alias, ".txt"))[
  file.exists(file.path(out, "manifests", paste0(empty$alias, ".txt")))])
message("🚫 ", nrow(empty), " samples without reads (no manifest): ", paste(empty$alias, collapse = ", "))
files <- filter(files, has_reads)
walk(seq_len(nrow(files)), \(i) {
  writeLines(c(
    paste("STUDY", study), paste("SAMPLE", files$alias[i]), paste("NAME", paste0("AHWAP_", files$alias[i])),
    paste("INSTRUMENT", settings$instrument), paste("INSERT_SIZE", settings$insert_size),
    "LIBRARY_SOURCE METAGENOMIC", "LIBRARY_SELECTION PCR", "LIBRARY_STRATEGY AMPLICON",
    "DESCRIPTION 16S rRNA V3-V4 amplicons, primers 341F/805R, MiSeq 2x300 run 151009_M00485_0230_000000000-AHWAP",
    paste("FASTQ", normalizePath(files$r1[i])), paste("FASTQ", normalizePath(files$r2[i]))),
    file.path(out, "manifests", paste0(files$alias[i], ".txt")))
})
todo <- names(sheet)[map_lgl(sheet, \(x) any(x == "TO_CONFIRM"))]
message(nrow(files), " samples with reads (manifests); ", nrow(sheet), " in the sample sheet; fields still TO_CONFIRM: ", paste(todo, collapse = "; "))
