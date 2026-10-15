# Phase 1: Hmsc timing pilot (fallback if the sjSDM partition is unusable) --
# Presence/absence (probit) with the same fixed effects as sjSDM model M2 and a
# spatial latent random effect at the sample level. Landscapes are placed far
# apart in coordinate space so that spatial dependence acts only within each
# landscape. Short MCMC run to measure time per iteration; not for inference.
# Usage: Rscript analysis/08_hmsc_pilot.R [samples] [thin] [transient] [nChains]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})

args <- commandArgs(trailingOnly = TRUE)
n_samples <- if (length(args) >= 1) as.integer(args[1]) else 50L
thin <- if (length(args) >= 2) as.integer(args[2]) else 1L
transient <- if (length(args) >= 3) as.integer(args[3]) else 50L
n_chains <- if (length(args) >= 4) as.integer(args[4]) else 2L

d <- readRDS("data/derived/phase1_inputs.rds")
s <- d$samples
X <- d$env[, c("land_id", "seed", "didinium", "paramecium", "colpidium", "edge")]

# Coordinates: each landscape shifted 100 units along x (lattice spans 1-10).
offset <- (as.integer(s$land_id) - 1) * 100
xy <- data.frame(x = s$x + offset, y = s$y)
rownames(xy) <- s$sample_id
study <- data.frame(sample = factor(s$sample_id))
rl_space <- HmscRandomLevel(sData = xy)

m <- Hmsc(Y = d$Y_pa, XData = X,
          XFormula = ~ land_id + seed + didinium + paramecium + colpidium + edge,
          studyDesign = study, ranLevels = list(sample = rl_space),
          distr = "probit")

t0 <- Sys.time()
m <- sampleMcmc(m, samples = n_samples, thin = thin, transient = transient,
                nChains = n_chains, nParallel = n_chains, verbose = 0)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
iters <- (transient + n_samples * thin)
saveRDS(m, sprintf("output/models/hmsc_pilot_s%d_t%d.rds", n_samples, thin))

timing <- tibble(model = "Hmsc PA spatial", otus = ncol(d$Y_pa), sites = nrow(d$Y_pa),
                 chains = n_chains, iterations_per_chain = iters,
                 seconds = round(secs, 1), sec_per_iter = round(secs / iters, 2))
print(timing)
# Extrapolation for a production run: 4 chains x (2500 transient + 250 x 10).
message(sprintf("Projected production run (5000 iterations/chain, chains in parallel): %.1f h",
                timing$sec_per_iter * 5000 / 3600))
