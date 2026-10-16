# Phase 1: Hmsc model with separate spatial and non-spatial random levels ----
# The alpha sensitivity check (docs/phase1_plan.md, section 22) showed that
# with a single random level the split between spatial structure and residual
# co-distribution is not identifiable. Here the two components get their own
# random levels on the same sampling units: "space" (2 spatial factors) and
# "sample" (3 non-spatial factors). Same fixed effects and MCMC settings as
# the main model; variance partitioning reports each level directly.
# Usage: Rscript analysis/14_hmsc_two_levels.R [samples] [thin] [transient] [nChains]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/hmsc_model.R")

args <- commandArgs(trailingOnly = TRUE)
n_samples <- if (length(args) >= 1) as.integer(args[1]) else 250L
thin <- if (length(args) >= 2) as.integer(args[2]) else 100L
transient <- if (length(args) >= 3) as.integer(args[3]) else 2500L
n_chains <- if (length(args) >= 4) as.integer(args[4]) else 4L
set.seed(20261016)

d <- readRDS("data/derived/phase1_inputs.rds")
m <- build_hmsc_m2_2lev(d, nf_sp = 2, nf_ns = 3)
t0 <- Sys.time()
m <- sampleMcmc(m, samples = n_samples, thin = thin, transient = transient,
                nChains = n_chains, nParallel = n_chains, verbose = 0)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

out_file <- sprintf("output/models/hmsc_m2_pa_2lev_s%d_t%d_tr%d_c%d.rds",
                    n_samples, thin, transient, n_chains)
saveRDS(m, out_file)

vp <- computeVariancePartitioning(m, group = c(1, 1, 1, 1, 2, 3, 4, 4, 5),
                                  groupnames = c("landscape", "seed", "didinium", "prey", "edge"))
vp_mean <- tibble(component = rownames(vp$vals), mean_fraction = rowMeans(vp$vals))
write_csv(vp_mean, sub("\\.rds$", "_vp.csv",
                       file.path("output/phase1/hmsc", basename(out_file))))
waic <- computeWAIC(m)
message(sprintf("Done: %s in %.1f min; WAIC = %.4f", out_file, mins, waic))
print(vp_mean)
