# Wed Oct 21 12:11:36 2026 ------------------------------
# Phase 1b: ASVs from the raw MiSeq reads (DADA2) ------------------------------
# Reprocesses the full 2015 run (151009_M00485_0230_000000000-AHWAP; 352
# samples, 2 x 300 bp, primers 341F/805R, V3-V4) into amplicon sequence
# variants, replacing the OTU table whose sequences and pipeline were not
# available (docs/phase1_plan.md section 48).
# Usage:
#   Rscript analysis/30_dada2.R prep [cores]            primer removal + quality profiles
#   Rscript analysis/30_dada2.R run <truncF> <truncR> [cores]
#   Rscript analysis/30_dada2.R fetch <ENA study accession>
#     downloads the deposited reads from ENA (as submitted, MD5-checked) into
#     data/raw/ena_<accession>/; then run prep and run with
#     DADA2_RAW=data/raw/ena_<accession> to reprocess from the archive.
# Inputs: data/raw/miseq_2015_AHWAP/**/*_R[12]_001.fastq.gz (read-only), or
#         the folder in DADA2_RAW;
#         data/reference/silva_138.2/ (Zenodo record 14169026).
# Outputs: data/derived/dada2/ (trimmed and filtered reads, checkpoints,
#          seqtab, taxonomy, read tracking) and output/phase1/dada2/.

suppressPackageStartupMessages({
  library(dada2)
  library(tidyverse)
})
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
arg <- \(i, default) if (length(args) >= i) args[i] else default
set.seed(20261021)
raw_dir <- Sys.getenv("DADA2_RAW", "data/raw/miseq_2015_AHWAP")

if (mode == "fetch") {
  # Files as submitted (submitted_ftp; read 1 then read 2, as in the Webin-CLI
  # manifests of analysis/34), renamed to the Illumina pattern used below.
  acc <- arg(2, NA); stopifnot(!is.na(acc))
  dest <- file.path("data/raw", paste0("ena_", acc))
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  report <- read_tsv(sprintf("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=%s&result=read_run&fields=run_accession,sample_alias,submitted_ftp,submitted_md5&format=tsv&limit=0", acc),
                  show_col_types = FALSE) |>
    separate_wider_delim(c(submitted_ftp, submitted_md5), ";", names = c("r1", "r2"))
  stopifnot(nrow(report) > 0)
  files <- report |>
    pivot_longer(c(submitted_ftp_r1, submitted_ftp_r2), names_to = "read", values_to = "url") |>
    mutate(read = sub("submitted_ftp_", "", read),
           md5 = if_else(read == "r1", submitted_md5_r1, submitted_md5_r2),
           path = file.path(dest, sprintf("Sample_%s_%s_L001_%s_001.fastq.gz", sample_alias, run_accession, toupper(read))))
  for (i in seq_len(nrow(files))) {
    if (!file.exists(files$path[i]) || unname(tools::md5sum(files$path[i])) != files$md5[i])
      download.file(paste0("https://", files$url[i]), files$path[i], mode = "wb", quiet = TRUE)
  }
  ok <- unname(tools::md5sum(files$path)) == files$md5
  write_tsv(select(files, run_accession, sample_alias, read, path, md5), file.path(dest, "ena_files.tsv"))
  message(sum(ok), " of ", nrow(files), " files downloaded with matching MD5")
  stopifnot(all(ok))
  quit(save = "no")
}
work <- "data/derived/dada2"
out_dir <- "output/phase1/dada2"
dir.create(file.path(work, "cutadapt"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(work, "filtered"), recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fwd_primer <- "CCTACGGGNGGCWGCAG"   # 341F (Herlemann et al. 2011)
rev_primer <- "GACTACHVGGGTATCTAATCC" # 805R

# Sample table: one row per sample, R1 and R2 paths. Sample names follow the
# OTU table ("Sample_H2-1-1"); one sample was labelled with a lower-case "n3".
# The two reads of a pair can sit in different download folders (part4/, rest/),
# so mates are matched by file name, not by path.
fq <- list.files(raw_dir, "_R[12]_001\\.fastq\\.gz$", recursive = TRUE, full.names = TRUE)
r1 <- fq[grepl("_R1_001", fq)]
samples <- tibble(r1 = r1, r2 = fq[match(sub("_R1_001", "_R2_001", basename(r1)), basename(fq))]) |>
  mutate(sample = sub("^(Sample_[^_]+)_.*", "\\1", basename(r1)),
         sample = sub("^Sample_n3", "Sample_N3", sample)) |>
  arrange(sample)
stopifnot(!anyDuplicated(samples$sample), all(file.exists(samples$r2)))
message(nrow(samples), " samples")
trim_r1 <- file.path(work, "cutadapt", paste0(samples$sample, "_R1.fastq.gz"))
trim_r2 <- file.path(work, "cutadapt", paste0(samples$sample, "_R2.fastq.gz"))

if (mode == "prep") {
  cores <- as.integer(arg(2, "8"))
  # 1. Primer removal: pairs without both primers are discarded.
  future::plan(future::multicore, workers = cores)
  logs <- furrr::future_map(seq_len(nrow(samples)), \(i) {
    system2("cutadapt", c("-g", fwd_primer, "-G", rev_primer, "--discard-untrimmed",
                          "-j", "1", "-o", trim_r1[i], "-p", trim_r2[i],
                          samples$r1[i], samples$r2[i], "--report=minimal"),
            stdout = TRUE, stderr = FALSE)
  })
  future::plan(future::sequential)
  cut <- map_dfr(logs, \(l) read_tsv(I(paste(l, collapse = "\n")), show_col_types = FALSE)) |>
    mutate(sample = samples$sample, .before = 1)
  write_csv(cut, file.path(out_dir, "cutadapt_summary.csv"))
  # 2. Aggregate quality profiles of 24 random samples, to choose truncLen.
  pick <- sample(seq_len(nrow(samples)), 24)
  ggsave(file.path(out_dir, "quality_R1.png"), plotQualityProfile(trim_r1[pick], aggregate = TRUE), width = 7, height = 4)
  ggsave(file.path(out_dir, "quality_R2.png"), plotQualityProfile(trim_r2[pick], aggregate = TRUE), width = 7, height = 4)
  message("cutadapt kept ", round(100 * sum(cut$out_reads) / sum(cut$in_reads), 1), "% of read pairs")
}

if (mode == "run") {
  trunc <- as.integer(args[2:3])
  cores <- as.integer(arg(4, "12"))
  keep <- file.exists(trim_r1) & file.exists(trim_r2)
  filt_r1 <- file.path(work, "filtered", basename(trim_r1))
  filt_r2 <- file.path(work, "filtered", basename(trim_r2))
  # 3. Quality filtering. R2 quality drops sharply after ~190 cycles, so R2
  # gets a looser expected-error limit; chosen on a 12-sample test (about 50%
  # of read pairs kept with truncLen 260/190; see docs/phase1_plan.md section 49).
  ft <- filterAndTrim(trim_r1[keep], filt_r1[keep], trim_r2[keep], filt_r2[keep],
                      truncLen = trunc, maxN = 0, maxEE = c(2, 4), truncQ = 2,
                      rm.phix = TRUE, compress = TRUE, multithread = cores)
  ok <- keep & file.exists(filt_r1)
  # 4. Error models and denoising (pseudo-pooling across samples).
  err_f <- learnErrors(filt_r1[ok], multithread = cores, randomize = TRUE)
  err_r <- learnErrors(filt_r2[ok], multithread = cores, randomize = TRUE)
  saveRDS(list(f = err_f, r = err_r), file.path(work, "errors.rds"))
  ggsave(file.path(out_dir, "errors_R1.png"), plotErrors(err_f, nominalQ = TRUE), width = 8, height = 7)
  ggsave(file.path(out_dir, "errors_R2.png"), plotErrors(err_r, nominalQ = TRUE), width = 8, height = 7)
  dd_f <- dada(filt_r1[ok], err = err_f, pool = "pseudo", multithread = cores)
  dd_r <- dada(filt_r2[ok], err = err_r, pool = "pseudo", multithread = cores)
  names(dd_f) <- names(dd_r) <- samples$sample[ok]
  saveRDS(list(f = dd_f, r = dd_r), file.path(work, "dada.rds"))
  # 5. Merge pairs, sequence table, length filter, chimeras.
  # With 260 + 190 bp, the longest V3-V4 amplicons (~430 bp) overlap by ~20 bp.
  merged <- mergePairs(dd_f, filt_r1[ok], dd_r, filt_r2[ok], minOverlap = 12)
  seqtab_all <- makeSequenceTable(merged)
  len <- nchar(colnames(seqtab_all))
  write_csv(as.data.frame(table(length = len)), file.path(out_dir, "asv_length_distribution.csv"))
  seqtab_len <- seqtab_all[, len >= 395 & len <= 435, drop = FALSE]
  seqtab <- removeBimeraDenovo(seqtab_len, method = "consensus", multithread = cores)
  saveRDS(seqtab, file.path(work, "seqtab_nochim.rds"))
  # 6. Taxonomy (SILVA 138.2).
  ref <- "data/reference/silva_138.2"
  tax <- assignTaxonomy(seqtab, file.path(ref, "silva_nr99_v138.2_toGenus_trainset.fa.gz"),
                        multithread = cores, outputBootstraps = TRUE)
  tax_sp <- addSpecies(tax$tax, file.path(ref, "silva_v138.2_assignSpecies.fa.gz"))
  saveRDS(list(tax = tax_sp, boot = tax$boot), file.path(work, "taxonomy.rds"))
  # 7. Read tracking per sample.
  n <- \(x) sum(getUniques(x))
  track <- tibble(sample = samples$sample) |>
    left_join(read_csv(file.path(out_dir, "cutadapt_summary.csv"), show_col_types = FALSE) |>
                select(sample, input = in_reads, primers = out_reads), by = "sample") |>
    left_join(tibble(sample = samples$sample[keep], filtered = ft[, "reads.out"]), by = "sample") |>
    left_join(tibble(sample = samples$sample[ok], denoised_f = map_dbl(dd_f, n),
                     merged = map_dbl(merged, n), length_ok = rowSums(seqtab_len),
                     nonchim = rowSums(seqtab)), by = "sample")
  write_csv(track, file.path(out_dir, "read_tracking.csv"))
  summ <- tibble(trunc_f = trunc[1], trunc_r = trunc[2], samples = sum(ok),
                 asvs_all = ncol(seqtab_all), asvs_length = ncol(seqtab_len), asvs = ncol(seqtab),
                 frac_reads_chimeric = 1 - sum(seqtab) / sum(seqtab_len),
                 frac_input_retained = sum(seqtab) / sum(track$input, na.rm = TRUE),
                 dada2 = as.character(packageVersion("dada2")))
  write_csv(summ, file.path(out_dir, "dada2_summary.csv"))
  print(summ)
}
