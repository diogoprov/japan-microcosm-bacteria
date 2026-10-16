# Phase 0: data curation ------------------------------------------------------
# Builds the derived objects used downstream from the read-only files in
# data/raw/. Run from the project root: Rscript analysis/01_curation.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})
source("R/functions.R")

raw <- \(f) file.path("data", "raw", f)
out <- \(f) file.path("data", "derived", f)

# 1. OTU table ----------------------------------------------------------------
otu_raw <- read_tsv(raw("otutable.tsv"), show_col_types = FALSE)
counts <- as.matrix(otu_raw[, -1])
rownames(counts) <- otu_raw$otu
# One sample was labelled with a lower-case treatment code ("n3").
colnames(counts) <- sub("^Sample_n3", "Sample_N3", colnames(counts))
stopifnot(!anyDuplicated(colnames(counts)))

# 2. Taxonomy -----------------------------------------------------------------
silva <- read_tsv(raw("taxonomy_silva.tsv"), show_col_types = FALSE) |>
  rename(silva_lca = lca, silva_hierarchy = hierarchy)
rdp <- parse_rdp(raw("taxonomy_rdp.tsv"))
taxonomy <- tibble(otu = rownames(counts)) |>
  left_join(silva, by = "otu") |>
  left_join(rdp, by = "otu") |>
  mutate(
    silva_domain = str_extract(silva_hierarchy, "^[^;]+"),
    is_chloroplast = str_detect(silva_hierarchy, "Chloroplast") |
      (rdp_domain == "Bacteria" & rdp_phylum == "Cyanobacteria/Chloroplast" &
         rdp_class == "Chloroplast"),
    is_mitochondria = str_detect(silva_hierarchy, "Mitochondri") |
      coalesce(rdp_family == "Mitochondria", FALSE),
    is_eukaryote = silva_domain == "Eukaryota",
    # Keep OTUs that are Bacteria/Archaea in either classifier and not
    # organellar or eukaryotic.
    is_prokaryote = (silva_domain %in% c("Bacteria", "Archaea") |
                       rdp_domain %in% c("Bacteria", "Archaea")) &
      !is_chloroplast & !is_mitochondria & !is_eukaryote,
    otu_class = case_when(
      is_eukaryote ~ "eukaryote",
      is_chloroplast ~ "chloroplast",
      is_mitochondria ~ "mitochondria",
      is_prokaryote ~ "prokaryote",
      TRUE ~ "unassigned"
    )
  )
stopifnot(identical(taxonomy$otu, rownames(counts)))

# 3. Patch metadata (masterfile) ----------------------------------------------
# Sheet "Landscape_r" holds landscape replicate r. Protist columns are coded
# <Species><Treatment><Week>, e.g. PH3 = Paramecium, High disturbance, week 3.
# E = 1 is a seed patch (verified against the week-6 protist file).
read_landscape <- function(r) {
  d <- read_excel(raw("masterfile.xlsx"), sheet = paste0("Landscape_", r))
  names(d)[1:2] <- c("x", "y")
  names(d) <- names(d) |> toupper() |> str_replace_all("[-]", "_") |>
    str_replace("CYSY", "CYST")
  names(d)[1:2] <- c("x", "y")
  map_dfr(c("N", "H"), \(tr) {
    wk <- 2:6
    get <- \(prefix, w) if (paste0(prefix, w) %in% names(d)) num(d[[paste0(prefix, w)]]) else NA_real_
    dist_cols <- paste0("H_DIST_WK", 2:5)
    dist_mat <- if (tr == "H") as.matrix(d[dist_cols]) else matrix(NA, nrow(d), 4)
    # Didinium inoculation (week 2): INOC_D in both treatments. It matches the
    # original design sheet (Landscapes_Japan-1.xlsx) exactly, and all
    # treatments shared starting conditions (2013 protocol). The extra
    # INOC_D_N column in landscape 2 is absent from the design and of unknown
    # meaning (K. Fukumori, pers. comm. 2026-10-16), so it is not used.
    inoc_d <- d$INOC_D
    base <- tibble(
      disturbance = tr, landscape = as.character(r), x = d$x, y = d$y,
      seed = d$E == 1,
      inoc_sp_code = d$INOC_SP,
      didinium_inoculated = !is.na(inoc_d) & inoc_d == 1,
      n_disturbances = rowSums(dist_mat == 1, na.rm = TRUE),
      patch_age = if (tr == "H") patch_age(dist_mat) else 6
    )
    for (w in wk) {
      base[[paste0("para_w", w)]] <- get(paste0("P", tr), w)
      base[[paste0("colp_w", w)]] <- get(paste0("C", tr), w)
      if (w >= 3) {
        base[[paste0("didi_w", w)]] <- get(paste0("D", tr), w)
        base[[paste0("cyst_w", w)]] <- get(paste0("D_CYST_", tr), w)
      }
    }
    base
  })
}
master <- map_dfr(2:3, read_landscape)

# Week-6 protist file (used in the JAE analyses) --------------------------------
prot6 <- read_cr_csv(raw("protists_week6.csv")) |>
  as_tibble() |>
  transmute(
    disturbance = if_else(treatment == "high_disturbance", "H", "N"),
    landscape = as.character(replicate_ID_number), x, y,
    resource = Resource, didinium_jae = Didinium == "present",
    paramecium = Paramecium, colpidium = Colpidium
  )

# Didinium presence used in the JAE variation partitioning (weeks 3-6) ----------
# Rows are ordered x-major within each week x replicate x treatment block
# (verified: week 6 matches the presence column of protists_week6.csv for all
# 400 patches). The flag behaves as an "established population": observed at
# least once (active or cyst) and not reset by a later disturbance.
did_jae <- read_cr_csv(raw("jae2017_didinium_all.csv")) |>
  as_tibble() |>
  filter(rep %in% 2:3, treatment %in% c("n", "h")) |>
  group_by(week, rep, treatment) |>
  mutate(row = row_number()) |>
  ungroup() |>
  transmute(disturbance = toupper(treatment), landscape = as.character(rep),
            x = (row - 1) %/% 10 + 1, y = (row - 1) %% 10 + 1,
            week = paste0("didinium_est_w", week), didinium = didinium == 1) |>
  pivot_wider(names_from = week, values_from = didinium)

# Chlorophyll fluorescence (week 6) --------------------------------------------
chla6 <- read_excel(raw("ecofunk_raw.xlsx"), .name_repair = "unique_quiet") |>
  filter(week == 6, Ecosystem_propriety == "Chlorophyll") |>
  transmute(
    disturbance = if_else(Disturbance_treatment == "High", "H", "N"),
    landscape = as.character(Landscape_Replicate),
    x = as.integer(x_coordinate), y = as.integer(y_coordinate),
    chla_w6 = Concentration
  )

patches <- prot6 |>
  left_join(master, by = c("disturbance", "landscape", "x", "y")) |>
  left_join(chla6, by = c("disturbance", "landscape", "x", "y")) |>
  left_join(did_jae, by = c("disturbance", "landscape", "x", "y")) |>
  mutate(
    # Consistency checks against the masterfile.
    check_seed = seed == (resource == "seed"),
    check_para = paramecium == para_w6,
    check_colp = colpidium == colp_w6,
    didinium_w6 = (coalesce(didi_w6, 0) + coalesce(cyst_w6, 0)) > 0,
    didinium_ever = (coalesce(didi_w3, 0) + coalesce(cyst_w3, 0) +
                       coalesce(didi_w4, 0) + coalesce(cyst_w4, 0) +
                       coalesce(didi_w5, 0) + coalesce(cyst_w5, 0) +
                       coalesce(didi_w6, 0) + coalesce(cyst_w6, 0)) > 0,
    didinium_w5 = (coalesce(didi_w5, 0) + coalesce(cyst_w5, 0)) > 0,
    disturbance = factor(disturbance, levels = c("N", "H"), labels = c("No", "High")),
    landscape = factor(landscape),
    patch_id = paste(disturbance, landscape, x, y, sep = "_")
  )
stopifnot(all(patches$check_seed), all(patches$check_para, na.rm = TRUE),
          all(patches$check_colp, na.rm = TRUE),
          identical(patches$didinium_jae, patches$didinium_est_w6))

# 2014 pilot: 20 whole samples (10 from N3, 10 from H3) removed before the
# full extraction (GFL protocol, summer 2014). Labels are "<Land>-<x>.<y>".
pilot <- read_excel(raw("pilot2014_key.xlsx"), .name_repair = "unique_quiet") |>
  mutate(m = str_match(sample, "([NH])(\\d)-(\\d+)\\.(\\d+)"),
         patch_id = paste(if_else(m[, 2] == "N", "No", "High"), m[, 3],
                          m[, 4], m[, 5], sep = "_"))
stopifnot(all(pilot$patch_id %in% patches$patch_id))
patches <- patches |> mutate(pilot_2014 = patch_id %in% pilot$patch_id)

# 4. Sample table ---------------------------------------------------------------
samples <- parse_sample_id(colnames(counts)) |>
  mutate(depth = colSums(counts),
         depth_prok = colSums(counts[taxonomy$otu_class == "prokaryote", ]),
         depth_euk = colSums(counts[taxonomy$otu_class == "eukaryote", , drop = FALSE]),
         depth_chloro = colSums(counts[taxonomy$otu_class == "chloroplast", , drop = FALSE])) |>
  left_join(select(patches, -disturbance, -landscape, -x, -y), by = "patch_id")
stopifnot(!anyNA(samples$resource))

# All 400 patches, flagging which were sequenced (for missingness checks).
patches <- patches |> mutate(sequenced = patch_id %in% samples$patch_id)

# 5. Save -------------------------------------------------------------------------
dir.create("data/derived", showWarnings = FALSE)
saveRDS(counts, out("otu_counts_all.rds"))
saveRDS(counts[taxonomy$otu_class == "prokaryote", ], out("otu_counts_prokaryote.rds"))
write_csv(taxonomy, out("taxonomy.csv"))
write_csv(samples, out("samples.csv"))
write_csv(patches, out("patches_all400.csv"))
message("Curation done: ", nrow(counts), " OTUs x ", ncol(counts), " samples; ",
        sum(taxonomy$otu_class == "prokaryote"), " prokaryotic OTUs.")
