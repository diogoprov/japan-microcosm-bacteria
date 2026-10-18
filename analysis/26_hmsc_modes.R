# Phase 1: latent-factor modes of the two-level Hmsc model (plan section 41) --
# Chains of the two-level model settle in different modes: the single
# spatial factor takes either ~40 % or ~20-27 % of the residual variance,
# and the modes do not mix within a chain. For each chain: mean alpha and the
# spatial share of the residual variance (trace of Lambda'Lambda of the
# "space" level over the sum of both levels). Chains are grouped by
# hierarchical clustering of their spatial share (complete linkage, cut at
# 0.05; with 0.1 the alpha = 0.5 and alpha = 1.0 chains merged), and the
# chains of each mode are saved as a separate model object (postList
# subset) so that analysis/10, 11 and 19 can be run per mode.
# Usage: Rscript analysis/26_hmsc_modes.R <model stub>

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})

stub <- commandArgs(trailingOnly = TRUE)[1]
out_dir <- "output/phase1/hmsc"
m <- readRDS(file.path("output/models", paste0(stub, ".rds")))

tr <- \(s, l) sum(s$Lambda[[l]]^2)
chains <- imap_dfr(m$postList, \(ch, i) tibble(
  chain = i,
  alpha_mean = mean(map_dbl(ch, \(s) m$rL[[1]]$alphapw[s$Alpha[[1]][1], 1])),
  space_share = mean(map_dbl(ch, \(s) tr(s, 1) / (tr(s, 1) + tr(s, 2)))),
  space_share_sd = sd(map_dbl(ch, \(s) tr(s, 1) / (tr(s, 1) + tr(s, 2))))))
cl <- if (nrow(chains) > 1) cutree(hclust(dist(chains$space_share)), h = 0.05) else 1L
# Modes numbered by decreasing spatial share.
ord <- order(-tapply(chains$space_share, cl, mean))
chains <- mutate(chains, mode = match(cl, ord))

modes <- chains |>
  group_by(mode) |>
  summarise(n_chains = n(), space_share = mean(space_share),
            alpha_mean = mean(alpha_mean), chains = paste(chain, collapse = " "))

for (k in modes$mode) {
  mk <- m
  mk$postList <- m$postList[chains$chain[chains$mode == k]]
  saveRDS(mk, file.path("output/models", sprintf("%s_mode%d.rds", stub, k)))
}
write_csv(chains, file.path(out_dir, paste0(stub, "_modes_by_chain.csv")))
write_csv(modes, file.path(out_dir, paste0(stub, "_modes.csv")))
print(chains, n = Inf)
print(modes)
