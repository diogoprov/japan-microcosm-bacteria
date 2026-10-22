# Thu Oct 22 17:20:31 2026 ------------------------------
# Phase 1b: phylogenetic signal in the ASV responses (post hoc) -----------------
# The Hmsc variant with a phylogenetic correlation matrix took ~19 s per
# iteration (joint update of 339 x 9 coefficients), about 6 days per chain,
# so it was cancelled (plan section 57). Instead, phylogenetic signal is
# measured in the responses already estimated: for each predictor, Pagel's
# lambda (likelihood-ratio test against lambda = 0) of the per-ASV posterior
# mean coefficients, on the ML tree (ultrametric version used for Hmsc) and
# on the taxonomy tree. Lambda rather than Blomberg's K: it has a
# likelihood-ratio test and is more robust to an imprecise tree (Münkemüller
# et al. 2012). No measurement error: with the posterior SD as se, lambda hit
# its bound (1, p = 1) for every term, because the posterior means are
# already shrunk and their SD is as large as their spread across ASVs.
# Coefficients from the converged posterior mode 1 of the 16-chain fit.
# Usage: PHASE1_DATA=asv Rscript analysis/38_phylo_signal_betas.R
# Output: output/phase1/extras_asv/phylo_signal_betas.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(ape)
  library(phytools)
})
source("R/functions.R")
stopifnot(phase1_source() == "asv")
set.seed(20261022)
m <- readRDS("output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_asv_mode1.rds")
p <- readRDS("data/derived/dada2/phylo_C.rds")
post <- getPostEstimate(m, "Beta")
terms <- c("seed", "paramecium", "colpidium", "didinium", "edge")
trees <- list(ml = p$ml, taxonomy = p$taxonomy)

res <- imap_dfr(trees, \(tr, tree_name) {
  tr <- keep.tip(tr, m$spNames)
  map_dfr(terms, \(k) {
    j <- which(m$covNames == k)
    x <- setNames(post$mean[j, ], m$spNames)[tr$tip.label]
    lam <- phylosig(tr, x, method = "lambda", test = TRUE)
    tibble(tree = tree_name, term = k, n_asv = length(x),
           lambda = lam$lambda, lambda_logL = lam$logL, lambda_p = lam$P)
  })
})
write_csv(res, "output/phase1/extras_asv/phylo_signal_betas.csv")
print(res, n = Inf)
