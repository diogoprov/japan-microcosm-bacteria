# Helper functions for data curation ------------------------------------------

# Some legacy CSVs were saved with classic Mac (CR-only) line endings.
read_cr_csv <- function(path) {
  txt <- readChar(path, file.size(path), useBytes = TRUE)
  txt <- gsub("\r\n?", "\n", txt)
  read.csv(text = txt, check.names = FALSE, stringsAsFactors = FALSE)
}

# Sample IDs look like "Sample_H2-10-1.merged": Disturbance+Landscape-X-Y.
parse_sample_id <- function(id) {
  code <- id |> sub(pattern = "^Sample_", replacement = "") |>
    sub(pattern = "\\.merged$", replacement = "")
  parts <- strsplit(code, "-", fixed = TRUE)
  tibble::tibble(
    sample_id = id,
    disturbance = toupper(substr(vapply(parts, `[`, "", 1), 1, 1)),
    landscape = substr(vapply(parts, `[`, "", 1), 2, 2),
    x = as.integer(vapply(parts, `[`, "", 2)),
    y = as.integer(vapply(parts, `[`, "", 3))
  ) |>
    dplyr::mutate(
      disturbance = factor(disturbance, levels = c("N", "H"),
                           labels = c("No", "High")),
      landscape = factor(landscape),
      land_id = interaction(disturbance, landscape, sep = "_", drop = TRUE),
      patch_id = paste(disturbance, landscape, x, y, sep = "_")
    )
}

# RDP classifier output: name;confidence pairs after "Root;100%".
parse_rdp <- function(path) {
  raw <- readr::read_tsv(path, col_names = c("otu", "lineage"),
                         show_col_types = FALSE)
  ranks <- c("domain", "phylum", "class", "order", "family", "genus")
  purrr::map2_dfr(raw$otu, raw$lineage, \(otu, lin) {
    tok <- strsplit(lin, ";", fixed = TRUE)[[1]]
    tok <- tok[nzchar(tok) & tok != "+"]
    tok <- gsub('"', "", tok)
    i <- which(tok == "Root")
    tok <- tok[-(1:(i + 1))]
    nm <- tok[seq(1, length(tok), by = 2)]
    cf <- as.numeric(sub("%", "", tok[seq(2, length(tok), by = 2)])) / 100
    out <- tibble::tibble(otu = otu)
    for (k in seq_along(ranks)) {
      out[[paste0("rdp_", ranks[k])]] <- if (k <= length(nm)) nm[k] else NA_character_
      out[[paste0("rdp_", ranks[k], "_conf")]] <- if (k <= length(cf)) cf[k] else NA_real_
    }
    out
  })
}

# Weeks since the patch was last defaunated (reset with sterile medium).
# Disturbances happened in weeks 2-5; sampling was week 6. Undisturbed
# patches are assigned the full experiment age (6 weeks).
patch_age <- function(dist_mat, weeks = 2:5, sample_week = 6) {
  apply(dist_mat, 1, \(r) {
    hit <- weeks[!is.na(r) & r == 1]
    if (length(hit) == 0) sample_week else sample_week - max(hit)
  })
}

num <- function(v) suppressWarnings(as.numeric(v))

# Phase 1 data source ---------------------------------------------------------
# PHASE1_DATA=asv switches the Phase 1 scripts from the original OTU table to
# the DADA2 ASVs (docs/phase1_plan.md sections 48-51). Inputs and model files
# of the ASV version carry the tag "_asv", so the OTU results stay intact.
phase1_source <- function() Sys.getenv("PHASE1_DATA", "otu")
phase1_tag <- function() if (phase1_source() == "asv") "_asv" else ""
phase1_inputs_file <- function() sprintf("data/derived/phase1_inputs%s.rds", phase1_tag())

# Counts (taxa x samples, columns in the order of sample_ids) and taxonomy of
# the current Phase 1 data source.
phase1_counts <- function(sample_ids) {
  if (phase1_source() == "asv") {
    asv <- readRDS("data/derived/dada2/asv_tables.rds")$asv
    key <- sub("\\.merged$", "", sample_ids)
    out <- matrix(0L, ncol(asv), length(sample_ids), dimnames = list(colnames(asv), sample_ids))
    has <- key %in% rownames(asv)
    out[, has] <- t(asv[key[has], ])
    out
  } else readRDS("data/derived/otu_counts_prokaryote.rds")[, sample_ids]
}
phase1_taxonomy <- function() {
  if (phase1_source() == "asv") {
    readRDS("data/derived/dada2/asv_tables.rds")$asv_tax |>
      dplyr::transmute(otu = asv, phylum = Phylum, family = Family, genus = Genus)
  } else readr::read_csv("data/derived/taxonomy.csv", show_col_types = FALSE) |>
    dplyr::transmute(otu, phylum = rdp_phylum, family = rdp_family, genus = rdp_genus)
}
