# Fri Oct 23 10:25:53 2026 ------------------------------
# Phase 1b: spatial autocorrelation of LCBD (Moran's I correlogram) -----------
# Are compositionally unique patches clustered in space, and does this
# differ between undisturbed and disturbed landscapes? Isotropic Moran's I of
# relative LCBD (log2; analysis/39) in each landscape, for distance classes of
# one lattice unit up to 6 ((0, 1] = rook neighbours; diagonals fall in
# (1, 2]), binary weights within each class, 999 permutations per class.
# Isotropic because dispersal in the experiment was symmetric among
# neighbouring patches and splitting pairs by direction would leave few
# pairs per class. Multiple tests within a landscape: progressive Bonferroni
# (class k tested at alpha / k).
# Usage: PHASE1_DATA=asv Rscript analysis/44_lcbd_correlogram.R
# Output: output/phase1/extras_asv/lcbd_correlogram.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(spdep)
})
source("R/functions.R")
set.seed(20261023)
out_dir <- paste0("output/phase1/extras", phase1_tag())
lands <- c("No_2", "No_3", "High_2", "High_3")
lcbd <- read_csv(file.path(out_dir, "lcbd_sites.csv"), show_col_types = FALSE) |>
  mutate(log2_rel = log2(LCBD_rel))

res <- map_dfr(lands, \(L) {
  dl <- filter(lcbd, land_id == L)
  xy <- cbind(dl$x, dl$y)
  map_dfr(1:6, \(k) {
    nb <- dnearneigh(xy, k - 1 + 1e-6, k + 1e-6)
    n_pairs <- sum(card(nb)) / 2
    mt <- moran.mc(dl$log2_rel, nb2listw(nb, style = "B", zero.policy = TRUE),
                   nsim = 999, zero.policy = TRUE)
    tibble(land_id = L, disturbance = dl$disturbance[1], class = k, n_pairs,
           moran_I = unname(mt$statistic), p = mt$p.value)
  }) |>
    mutate(p_progressive = pmin(1, p * class), signif = p_progressive < 0.05)
})
write_csv(res, file.path(out_dir, "lcbd_correlogram.csv"))
print(res, n = Inf)
