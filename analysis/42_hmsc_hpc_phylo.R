# Thu Oct 22 21:13:41 2026 ------------------------------
# Phase 1b: phylogenetic variant of the main occurrence model with Hmsc-HPC ---
# Same model as the main ASV fit (fine alpha grid, 1 spatial + 2 non-spatial
# factors; 16 chains, 250 samples, thin 100, transient 2500) plus the ML tree
# of the ASVs (ultrametric, analysis/32) with phyloFast, which targets the
# same posterior as the dense C matrix (Hmsc 3.4-1 documentation). Fitted
# with Hmsc-HPC (benchmark: analysis/41, plan section 58).
# Modes:
#   export: builds the model and the HPC initialisation (16 chains)
#   import: reads the four batches of chains fitted by Hmsc-HPC, builds the
#           fitted model, and compares it with the main model (posterior
#           mode 1): rho, convergence, per-chain modes (spatial share of the
#           residual variance, as in analysis/26), number of ASVs with
#           support > 0.95 per predictor, and agreement of the coefficients.
# Uses the development Hmsc-R in ~/.venvs/hmsc-hpc/Rlib (see analysis/41).
# Second argument "depth": adds log sequencing depth as a covariate (2026-10-23;
# plan section 61), with its own folder and output names.
# Usage: PHASE1_DATA=asv Rscript analysis/42_hmsc_hpc_phylo.R export|import [depth]
# Output: output/models/hmsc_hpc_phylo/, output/phase1/extras_asv/hmsc_phylo_*.csv

.libPaths(c(path.expand("~/.venvs/hmsc-hpc/Rlib"), .libPaths()))
suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(ape)
})
source("R/hmsc_model.R")
source("R/functions.R")
stopifnot(phase1_source() == "asv")
step <- commandArgs(trailingOnly = TRUE)[1]
with_depth <- identical(commandArgs(trailingOnly = TRUE)[2], "depth")
vsfx <- if (with_depth) "_depth" else ""
n_samples <- 250L; thin <- 100L; transient <- 2500L; n_chains <- 16L
run_dir <- paste0("output/models/hmsc_hpc_phylo", vsfx)
# HPC_TEST=1: tiny run (3 samples) in a separate folder, to test the pipeline.
if (Sys.getenv("HPC_TEST") == "1") { n_samples <- 3L; thin <- 1L; transient <- 1L; run_dir <- paste0(run_dir, "_test") }
out_dir <- paste0("output/phase1/extras", phase1_tag())
dir.create(run_dir, showWarnings = FALSE)
set.seed(20261023)

d <- readRDS(phase1_inputs_file())
p <- readRDS("data/derived/dada2/phylo_C.rds")
a <- seq(0.5, 12, by = 0.5)
m0 <- build_hmsc_m2_2lev(d, nf_sp = 1, nf_ns = 2, alphapw = cbind(a, 1 / length(a)), depth = with_depth)
m <- Hmsc(Y = m0$Y, XData = m0$XData, XFormula = m0$XFormula,
          phyloTree = keep.tip(p$ml, colnames(d$Y_pa)), phyloFast = TRUE,
          studyDesign = m0$studyDesign, ranLevels = m0$ranLevels, distr = "probit")

if (step == "export") {
  init <- sampleMcmc(m, samples = n_samples, thin = thin, transient = transient,
                     nChains = n_chains, verbose = 0, engine = "HPC")
  saveRDS(init, file.path(run_dir, "init.rds"))
  saveRDS(m, file.path(run_dir, "unfitted.rds"))
  message("exported")
  quit(save = "no")
}

# import ----------------------------------------------------------------------
posts <- map(0:3, \(b) readRDS(file.path(run_dir, sprintf("post_batch%d.rds", b))))
post_list <- flatten(map(posts, "list"))
stopifnot(length(post_list) == n_chains)
fit <- importPosteriorFromHPC(m, post_list, n_samples, thin, transient)
if (Sys.getenv("HPC_TEST") != "1") saveRDS(fit, sprintf("output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_phyloml%s_hpc_asv.rds", vsfx))

# Per-chain modes (spatial share of the residual variance) and rho.
tr <- \(s, l) sum(s$Lambda[[l]]^2)
rho_of <- \(s) s$rho[1]
chains <- imap_dfr(fit$postList, \(ch, i) tibble(
  chain = i,
  space_share = mean(map_dbl(ch, \(s) tr(s, 1) / (tr(s, 1) + tr(s, 2)))),
  rho = mean(map_dbl(ch, rho_of))))
cl <- if (nrow(chains) > 1) cutree(hclust(dist(chains$space_share)), h = 0.05) else 1L
chains <- mutate(chains, mode = match(cl, order(-tapply(chains$space_share, cl, mean))))

# Convergence of Beta within the largest mode, and supported effects.
big <- as.integer(names(which.max(table(chains$mode))))
fk <- fit; fk$postList <- fit$postList[chains$chain[chains$mode == big]]
# R-hat and ESS straight from the posterior samples: convertToCodaObject() in
# Hmsc 3.4-1 fails on imported HPC fits (alpha holds only the spatial level).
beta_mc <- coda::mcmc.list(map(fk$postList, \(ch) coda::mcmc(t(sapply(ch, \(s) as.vector(s$Beta))))))
psrf <- coda::gelman.diag(beta_mc, multivariate = FALSE, autoburnin = FALSE)$psrf[, 1]
ess <- coda::effectiveSize(beta_mc)
terms <- c("seed", "didinium", "paramecium", "colpidium", "edge")
pe <- getPostEstimate(fk, "Beta")
m1 <- readRDS("output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_asv_mode1.rds")
pe1 <- Hmsc::getPostEstimate(m1, "Beta")
effects <- map_dfr(terms, \(k) {
  j <- which(fit$covNames == k); j1 <- which(m1$covNames == k)
  tibble(term = k,
         n_pos_phylo = sum(pe$support[j, ] > 0.95), n_neg_phylo = sum(pe$supportNeg[j, ] > 0.95),
         n_pos_main = sum(pe1$support[j1, ] > 0.95), n_neg_main = sum(pe1$supportNeg[j1, ] > 0.95),
         spearman_vs_main = cor(pe$mean[j, ], pe1$mean[j1, m1$spNames %in% fit$spNames], method = "spearman"))
})
if (Sys.getenv("HPC_TEST") == "1") out_dir <- run_dir
write_csv(chains, file.path(out_dir, paste0("hmsc_phylo", vsfx, "_chains.csv")))
write_csv(effects, file.path(out_dir, paste0("hmsc_phylo", vsfx, "_effects.csv")))
write_csv(tibble(mode_used = big, n_chains_mode = sum(chains$mode == big),
                 psrf_max = max(psrf, na.rm = TRUE), psrf_q95 = quantile(psrf, 0.95, na.rm = TRUE),
                 ess_min = min(ess), ess_median = median(ess),
                 rho_mean = mean(chains$rho[chains$mode == big])),
          file.path(out_dir, paste0("hmsc_phylo", vsfx, "_summary.csv")))
print(chains, n = Inf)
print(effects)
message("import done")
