# Phase 1: Hmsc model with separate spatial and non-spatial random levels ----
# The alpha sensitivity check (docs/phase1_plan.md, section 22) showed that
# with a single random level the split between spatial structure and residual
# co-distribution is not identifiable. Here the two components get their own
# random levels on the same sampling units: "space" (2 spatial factors) and
# "sample" (3 non-spatial factors). Same fixed effects and MCMC settings as
# the main model; variance partitioning reports each level directly.
# Optional alpha grid for the spatial level, without alpha = 0 so the level
# cannot collapse into a second non-spatial one (section 27 of the plan):
#   fine:   0.5 to 12 by 0.5 (within-landscape scales), uniform weights
#   defpos: Hmsc default grid without 0 (3.09 to 309), uniform weights
#   logwide: 30 log-spaced values from 0.25 to 50, uniform weights
#            (robustness check of the fine grid, section 28)
#   a<value>: alpha fixed at one value (e.g. a1.5); the fine grid is
#            multimodal (chains stuck at 0.5, 1.0 or 1.5; section 40), so
#            each mode is fitted separately and compared by WAIC
# The argument "noprey" drops the prey abundances (M1a, cascade test). The
# optional ninth argument adds a phylogenetic correlation matrix (ASVs only;
# analysis/32): "phyloml" (IQ-TREE tree) or "phylotax" (taxonomy tree).
# Usage: Rscript analysis/14_hmsc_two_levels.R [samples] [thin] [transient] [nChains]
#        [grid: default|fine|defpos|logwide|a<value>] [nf_sp] [nf_ns] [prey|noprey]
#        [none|phyloml|phylotax]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/hmsc_model.R")
source("R/functions.R")

args <- commandArgs(trailingOnly = TRUE)
n_samples <- if (length(args) >= 1) as.integer(args[1]) else 250L
thin <- if (length(args) >= 2) as.integer(args[2]) else 100L
transient <- if (length(args) >= 3) as.integer(args[3]) else 2500L
n_chains <- if (length(args) >= 4) as.integer(args[4]) else 4L
grid <- if (length(args) >= 5) args[5] else "default"
nf_sp <- if (length(args) >= 6) as.integer(args[6]) else 2L
nf_ns <- if (length(args) >= 7) as.integer(args[7]) else 3L
prey <- !(length(args) >= 8 && args[8] == "noprey")
phylo <- if (length(args) >= 9) args[9] else "none"
C <- switch(phylo, none = NULL,
            phyloml = readRDS("data/derived/dada2/phylo_C.rds")$C_ml,
            phylotax = readRDS("data/derived/dada2/phylo_C.rds")$C_tax,
            stop("phylo must be none, phyloml or phylotax"))
set.seed(20261016)

d <- readRDS(phase1_inputs_file())
m <- build_hmsc_m2_2lev(d, nf_sp = nf_sp, nf_ns = nf_ns, prey = prey, C = C)
alphapw <- if (grepl("^a[0-9.]+$", grid)) cbind(as.numeric(sub("^a", "", grid)), 1) else switch(grid,
  default = NULL,
  fine = { a <- seq(0.5, 12, by = 0.5); cbind(a, 1 / length(a)) },
  defpos = { a <- m$rL$space$alphapw[-1, 1]; cbind(a, 1 / length(a)) },
  logwide = { a <- exp(seq(log(0.25), log(50), length.out = 30)); cbind(a, 1 / length(a)) },
  stop("grid must be default, fine, defpos, logwide or a<value>"))
if (!is.null(alphapw))
  m <- build_hmsc_m2_2lev(d, nf_sp = nf_sp, nf_ns = nf_ns, alphapw = alphapw, prey = prey, C = C)
t0 <- Sys.time()
m <- sampleMcmc(m, samples = n_samples, thin = thin, transient = transient,
                nChains = n_chains, nParallel = n_chains, verbose = 0)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

suffix <- if (grid == "default" && nf_sp == 2 && nf_ns == 3) "" else
  sprintf("_%s_nf%d%d", grid, nf_sp, nf_ns)
if (!prey) suffix <- paste0(suffix, "_noprey")
if (phylo != "none") suffix <- paste0(suffix, "_", phylo)
suffix <- paste0(suffix, phase1_tag())
out_file <- sprintf("output/models/hmsc_m2_pa_2lev_s%d_t%d_tr%d_c%d%s.rds",
                    n_samples, thin, transient, n_chains, suffix)
saveRDS(m, out_file)

vp <- if (prey) computeVariancePartitioning(m, group = c(1, 1, 1, 1, 2, 3, 4, 4, 5),
                                            groupnames = c("landscape", "seed", "didinium", "prey", "edge")) else
  computeVariancePartitioning(m, group = c(1, 1, 1, 1, 2, 3, 4),
                              groupnames = c("landscape", "seed", "didinium", "edge"))
vp_mean <- tibble(component = rownames(vp$vals), mean_fraction = rowMeans(vp$vals))
write_csv(vp_mean, sub("\\.rds$", "_vp.csv",
                       file.path("output/phase1/hmsc", basename(out_file))))
waic <- computeWAIC(m)
message(sprintf("Done: %s in %.1f min; WAIC = %.4f", out_file, mins, waic))
print(vp_mean)
