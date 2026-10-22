# Phase 1: model matrices -----------------------------------------------------
# Builds responses (presence/absence and abundance), environmental predictors
# and landscape-specific MEMs for the sjSDM / db-RDA analyses.
# Requires analysis/03_spatial.R. Run from the project root:
# Rscript analysis/04_prepare_phase1.R
# With PHASE1_DATA=asv the responses come from the DADA2 ASVs
# (analysis/30-31) and the output is data/derived/phase1_inputs_asv.rds.

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
})
source("R/functions.R")

min_depth <- 2000
prev_window <- c(0.10, 0.90)
n_abund <- 150
set.seed(20261015)

counts <- readRDS("data/derived/otu_counts_prokaryote.rds")
samples <- read_csv("data/derived/samples.csv", show_col_types = FALSE)
if (phase1_source() == "asv") {
  # Curated ASV table (no chloroplasts, mitochondria or kingdom-unclassified
  # ASVs), taxa x samples, with the sample IDs of samples.csv.
  asv <- readRDS("data/derived/dada2/asv_tables.rds")$asv
  # Samples with no reads after filtering are absent from the ASV table.
  key <- sub("\\.merged$", "", samples$sample_id)
  counts <- matrix(0L, ncol(asv), nrow(samples), dimnames = list(colnames(asv), samples$sample_id))
  has <- key %in% rownames(asv)
  counts[, has] <- t(asv[key[has], ])
  samples$depth_prok <- colSums(counts)
}
samples <- samples |>
  filter(depth_prok >= min_depth) |>
  mutate(land_id = factor(land_id, c("No_2", "No_3", "High_2", "High_3"))) |>
  arrange(land_id, x, y)
x <- t(counts[, samples$sample_id])

# Responses -------------------------------------------------------------------
pa <- (x > 0) * 1
prev <- colMeans(pa)
Y_pa <- pa[, prev >= prev_window[1] & prev <= prev_window[2]]

rar <- rrarefy(x, min_depth)
rel_mean <- colMeans(x / rowSums(x))
Y_ab <- rar[, names(sort(rel_mean, decreasing = TRUE))[seq_len(n_abund)]]

# Environment -----------------------------------------------------------------
# Number of lattice neighbours (2 = corner, 3 = edge, 4 = interior).
n_neigh <- \(x, y) (x > 1) + (x < 10) + (y > 1) + (y < 10)
env <- samples |>
  transmute(
    land_id,
    seed = as.numeric(resource == "seed"),
    didinium = as.numeric(didinium_jae),
    paramecium = as.numeric(scale(log1p(paramecium))),
    colpidium = as.numeric(scale(log1p(colpidium))),
    edge = as.numeric(n_neigh(x, y) < 4),
    patch_age = patch_age,
    chla = as.numeric(scale(log(chla_w6))),
    row_x = factor(x),
    pilot_2014 = pilot_2014
  ) |>
  as.data.frame()

# Spatial: positive MEMs of the full 10 x 10 rook lattice (no torus), from
# analysis/03_spatial.R, subset to sequenced patches and combined
# block-diagonally so each landscape has its own spatial coefficients. -------
spatial <- readRDS("data/derived/spatial_lattice.rds")
grid_key <- paste(spatial$grid$x, spatial$grid$y, sep = "_")
lattice_block <- function(mem_lattice) {
  mem_lattice <- as.matrix(mem_lattice)
  rownames(mem_lattice) <- grid_key
  map(levels(samples$land_id), \(L) {
    i <- which(samples$land_id == L)
    m <- matrix(0, nrow(samples), ncol(mem_lattice),
                dimnames = list(NULL, paste0(L, "_", colnames(mem_lattice))))
    m[i, ] <- mem_lattice[paste(samples$x[i], samples$y[i], sep = "_"), ]
    m
  }) |> reduce(cbind)
}
mem_full <- spatial$mem
mem_block <- lattice_block(spatial$mem)
mem_block_torus <- lattice_block(spatial$mem_torus)

# Spatial CV folds: 5 x 5 quadrants within each landscape -------------------------
fold <- with(samples, as.integer(factor(paste((x > 5), (y > 5)))))

dir.create("output/models", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(samples = samples, Y_pa = Y_pa, Y_ab = Y_ab, env = env,
             mem = mem_block, mem_torus = mem_block_torus,
             fold = fold, rarefied_counts = rar),
        phase1_inputs_file())

message("Samples: ", nrow(samples), " | PA OTUs: ", ncol(Y_pa),
        " | abundance OTUs: ", ncol(Y_ab), " (", round(100 * sum(rar[, colnames(Y_ab)]) / sum(rar), 1),
        "% of rarefied reads) | MEMs per landscape: ", ncol(mem_full),
        " | total MEM columns: ", ncol(mem_block))
