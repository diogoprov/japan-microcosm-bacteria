# Phase 1: sensitivity of the Hmsc partition to the spatial scale (alpha) ----
# The alpha sampler stayed at a single grid value (alpha ~ 3.1) in the main
# model, so the spatial scale was effectively fixed. Here the nfMax = 3 model
# is refitted with the alpha grid restricted to {0, alpha*} (prior 0.5 each):
#   S0: alpha = 0 only (no spatial structure)
#   S1: alpha* = 1.5 (about half the estimated scale)
#   S2: alpha* = 6.2 (about double)
# Outputs: fitted model, convergence diagnostics (analysis/10), split variance
# partitioning (analysis/11) and WAIC.
# Usage: Rscript analysis/13_hmsc_alpha_sens.R <S0|S1|S2>

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/hmsc_model.R")
source("R/functions.R")

run <- commandArgs(trailingOnly = TRUE)[1]
alphapw <- switch(run,
  S0 = matrix(c(0, 1), nrow = 1),
  S1 = cbind(c(0, 1.5), c(0.5, 0.5)),
  S2 = cbind(c(0, 6.2), c(0.5, 0.5)),
  stop("run must be S0, S1 or S2"))
set.seed(20261016)

d <- readRDS(phase1_inputs_file())
m <- build_hmsc_m2(d, nf_max = 3, alphapw = alphapw)
t0 <- Sys.time()
m <- sampleMcmc(m, samples = 250, thin = 100, transient = 2500,
                nChains = 4, nParallel = 4, verbose = 0)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

out_file <- sprintf("output/models/hmsc_m2_pa_alpha_%s%s.rds", run, phase1_tag())
saveRDS(m, out_file)
waic <- computeWAIC(m)
write_csv(tibble(run = run, waic = waic, minutes = mins),
          sprintf("output/phase1/hmsc/hmsc_m2_pa_alpha_%s%s_waic.csv", run, phase1_tag()))
message(sprintf("Done: %s in %.1f min; WAIC = %.4f", out_file, mins, waic))
