# Phase 1: Hmsc production fit — presence/absence, model M2 ------------------
# Probit JSDM for the 466 OTUs with 10-90% prevalence. Fixed effects as in the
# Phase 1 plan (landscape, seed, Didinium, prey abundances, lattice edge) and a
# spatial latent random effect at the sample level. Landscapes are shifted 100
# coordinate units apart so spatial dependence acts only within landscapes.
# Priors are the Hmsc defaults (listed in the saved object, see
# analysis/10_hmsc_diagnostics.R).
# Usage: Rscript analysis/09_hmsc_fit.R [samples] [thin] [transient] [nChains] [nfMax]
# nfMax = Inf (default) lets Hmsc adapt the number of latent factors.

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})

args <- commandArgs(trailingOnly = TRUE)
n_samples <- if (length(args) >= 1) as.integer(args[1]) else 250L
thin <- if (length(args) >= 2) as.integer(args[2]) else 10L
transient <- if (length(args) >= 3) as.integer(args[3]) else 2500L
n_chains <- if (length(args) >= 4) as.integer(args[4]) else 4L
nf_max <- if (length(args) >= 5) as.numeric(args[5]) else Inf
set.seed(20261015)

d <- readRDS("data/derived/phase1_inputs.rds")
s <- d$samples
X <- d$env[, c("land_id", "seed", "didinium", "paramecium", "colpidium", "edge")]

xy <- data.frame(x = s$x + (as.integer(s$land_id) - 1) * 100, y = s$y)
rownames(xy) <- s$sample_id
study <- data.frame(sample = factor(s$sample_id))
rl <- HmscRandomLevel(sData = xy)
if (is.finite(nf_max)) rl <- setPriors(rl, nfMax = nf_max, nfMin = min(2, nf_max))

m <- Hmsc(Y = d$Y_pa, XData = X,
          XFormula = ~ land_id + seed + didinium + paramecium + colpidium + edge,
          studyDesign = study,
          ranLevels = list(sample = rl),
          distr = "probit")

t0 <- Sys.time()
m <- sampleMcmc(m, samples = n_samples, thin = thin, transient = transient,
                nChains = n_chains, nParallel = n_chains, verbose = 0)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

out_file <- sprintf("output/models/hmsc_m2_pa_s%d_t%d_tr%d_c%d%s.rds",
                    n_samples, thin, transient, n_chains,
                    if (is.finite(nf_max)) paste0("_nf", nf_max) else "")
saveRDS(m, out_file)
message(sprintf("Done: %s in %.1f min", out_file, mins))
