# Phase 1: model variants of the main two-level Hmsc (plan sections 5 and 7) --
# Same random structure, alpha grid ("fine", 0.5-12) and MCMC settings as the
# main model (1 spatial + 2 non-spatial factors; 250 samples, thin 100,
# transient 2500, 4 chains). Variants:
#   m4_high     disturbed landscapes only (n = 150), with patch age as a fixed
#               effect (M4). OTUs with prevalence < 0.05 or > 0.95 within the
#               subset are dropped.
#   m3_protists presence of Paramecium, Colpidium and Didinium added as
#               responses; fixed effects landscape, seed and edge (M3). The
#               residual protist-bacteria associations complement the
#               cascade test.
#   s_nopilot   without the two pilot_2014 patches.
#   s_didcount  Didinium as standardised log(1 + count) at week 6 instead of
#               the established-population flag.
#   s_rowbatch  lattice row (x) as a factor, a proxy for sequencing batch.
# Usage: Rscript analysis/24_hmsc_variants.R <variant>

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/hmsc_model.R")

variant <- commandArgs(trailingOnly = TRUE)[1]
set.seed(20261016)
d <- readRDS("data/derived/phase1_inputs.rds")
s <- d$samples
X <- d$env
Y <- d$Y_pa
base <- ~ land_id + seed + didinium + paramecium + colpidium + edge
keep <- rep(TRUE, nrow(s))
f <- base

if (variant == "m4_high") {
  keep <- s$disturbance == "High"
  f <- ~ land_id + seed + didinium + paramecium + colpidium + edge + patch_age
} else if (variant == "m3_protists") {
  Y <- cbind(Y, prot_paramecium = as.numeric(s$paramecium > 0),
             prot_colpidium = as.numeric(s$colpidium > 0),
             prot_didinium = as.numeric(s$didinium_jae))
  f <- ~ land_id + seed + edge
} else if (variant == "s_nopilot") {
  keep <- !s$pilot_2014
} else if (variant == "s_didcount") {
  X$didinium <- as.numeric(scale(log1p(s$didi_w6)))
} else if (variant == "s_rowbatch") {
  f <- ~ land_id + seed + didinium + paramecium + colpidium + edge + row_x
} else stop("unknown variant")

# Only the variables in the formula (chla has a missing value).
s <- s[keep, ]; X <- droplevels(X[keep, all.vars(f), drop = FALSE]); Y <- Y[keep, ]
if (variant == "m4_high") {
  prev <- colMeans(Y)
  Y <- Y[, prev >= 0.05 & prev <= 0.95]
}
message(sprintf("%s: %d samples, %d responses", variant, nrow(Y), ncol(Y)))

a <- seq(0.5, 12, by = 0.5)
m <- build_hmsc_2lev_custom(Y, X, f, s, alphapw = cbind(a, 1 / length(a)))
t0 <- Sys.time()
m <- sampleMcmc(m, samples = 250, thin = 100, transient = 2500, nChains = 4,
                nParallel = 4, verbose = 0)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
out_file <- sprintf("output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12_%s.rds", variant)
saveRDS(m, out_file)
vp <- computeVariancePartitioning(m)
vp_mean <- tibble(component = rownames(vp$vals), mean_fraction = rowMeans(vp$vals))
write_csv(vp_mean, sub("\\.rds$", "_vp.csv", file.path("output/phase1/hmsc", basename(out_file))))
message(sprintf("Done: %s in %.1f min; WAIC = %.4f", out_file, mins, computeWAIC(m)))
print(vp_mean)
