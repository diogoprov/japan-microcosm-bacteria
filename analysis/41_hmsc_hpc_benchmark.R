# Thu Oct 22 20:50:16 2026 ------------------------------
# Phase 1b: benchmark of Hmsc-HPC (TensorFlow) for the phylogenetic variant ---
# The phylogenetic Hmsc in R took ~19 s per iteration (section 57), so it was
# replaced by a post hoc Pagel's lambda. Hmsc-HPC (Rahman et al. 2024)
# implements the same sampler in TensorFlow, including a tree-based
# ("phyloFast") update of the coefficients. This script times short runs of
# the main model (fine alpha grid, 1 spatial + 2 non-spatial factors, ASVs)
# in three versions: without phylogeny, with the correlation matrix C of the
# ML tree, and with the ML tree itself (phyloFast). One chain each, CPU only
# (TensorFlow on macOS has no float64 GPU backend).
# Python environment: ~/.venvs/hmsc-hpc (Python 3.12, TensorFlow 2.21,
# hmsc-hpc from GitHub installed without the CUDA dependency). Hmsc-HPC needs
# the development Hmsc-R (3.4-1, GitHub), installed in ~/.venvs/hmsc-hpc/Rlib
# so that the main analyses keep the CRAN version.
# Usage: PHASE1_DATA=asv Rscript analysis/41_hmsc_hpc_benchmark.R [samples] [thin] [transient] [fp]
# Output: output/phase1/extras_asv/hmsc_hpc_benchmark.csv

.libPaths(c(path.expand("~/.venvs/hmsc-hpc/Rlib"), .libPaths()))
suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(ape)
})
source("R/hmsc_model.R")
source("R/functions.R")
stopifnot(phase1_source() == "asv")
args <- commandArgs(trailingOnly = TRUE)
n_samples <- if (length(args) >= 1) as.integer(args[1]) else 20L
thin <- if (length(args) >= 2) as.integer(args[2]) else 5L
transient <- if (length(args) >= 3) as.integer(args[3]) else 50L
fp <- if (length(args) >= 4) as.integer(args[4]) else 64L
python <- path.expand("~/.venvs/hmsc-hpc/bin/python")
bench_dir <- "output/models/hpc_bench"
dir.create(bench_dir, showWarnings = FALSE)
set.seed(20261022)

d <- readRDS(phase1_inputs_file())
p <- readRDS("data/derived/dada2/phylo_C.rds")
a <- seq(0.5, 12, by = 0.5)
alphapw <- cbind(a, 1 / length(a))
tree <- keep.tip(p$ml, colnames(d$Y_pa))
m_none <- build_hmsc_m2_2lev(d, nf_sp = 1, nf_ns = 2, alphapw = alphapw)
m_C <- build_hmsc_m2_2lev(d, nf_sp = 1, nf_ns = 2, alphapw = alphapw, C = p$C_ml)
# Same model with the tree instead of C, so that Hmsc-HPC can use phyloFast.
m_tree <- Hmsc(Y = m_none$Y, XData = m_none$XData, XFormula = m_none$XFormula,
               phyloTree = tree, phyloFast = TRUE, studyDesign = m_none$studyDesign,
               ranLevels = m_none$ranLevels, distr = "probit")

n_iter <- transient + n_samples * thin
res <- imap_dfr(list(none = m_none, C = m_C, tree = m_tree), \(m, v) {
  init <- sampleMcmc(m, samples = n_samples, thin = thin, transient = transient,
                     nChains = 1, verbose = 0, engine = "HPC")
  init_file <- file.path(bench_dir, sprintf("init_%s.rds", v))
  post_file <- file.path(bench_dir, sprintf("post_%s.rds", v))
  saveRDS(init, init_file)
  t0 <- Sys.time()
  status <- system2(python, c("-m hmsc.run_gibbs_sampler", "--input", init_file, "--output", post_file,
                              "--samples", n_samples, "--transient", transient, "--thin", thin,
                              "--verbose", 50, "--fp", fp),
                    env = "TF_CPP_MIN_LOG_LEVEL=3")
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  hpc_time <- if (file.exists(post_file)) as.numeric(readRDS(post_file)[["time"]]) else NA_real_
  message(sprintf("%s: status %s, %.1f s wall, %.1f s sampler, %d iterations", v, status, wall, hpc_time, n_iter))
  tibble(variant = v, fp, n_iter, status, wall_s = wall, sampler_s = hpc_time,
         s_per_iter = hpc_time / n_iter,
         h_per_chain_27500 = hpc_time / n_iter * 27500 / 3600)
})
write_csv(res, file.path(paste0("output/phase1/extras", phase1_tag()), "hmsc_hpc_benchmark.csv"))
print(res)
