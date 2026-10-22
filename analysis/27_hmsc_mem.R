# Phase 1: Hmsc with space as Moran's eigenvector maps (fixed effects) -------
# The latent spatial factor of the two-level model is not identified against
# the non-spatial factors (plan sections 41-42). Here space enters as fixed
# effects: the first k MEMs (largest Moran's I, broad scales) of the 10 x 10
# rook lattice of each landscape, block-diagonal (each landscape's MEMs are
# zero outside it; analysis/04). One non-spatial random level (2 latent
# factors) holds residual co-distribution. Fixed effects as in the main model.
# Responses:
#   pa  presence-absence of the 466 OTUs (probit).
#   ab  abundance conditional on presence of the 150 most abundant OTUs:
#       log(rarefied count) where present, NA where absent (normal), i.e. the
#       abundance part of a hurdle model.
# k = 0 fits the same model without MEMs (reference for the spatial CV).
# Usage: Rscript analysis/27_hmsc_mem.R <pa|ab> [k = 5] [nChains = 8]
#        [samples = 250] [thin = 100] [transient = 2500]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/functions.R")

args <- commandArgs(trailingOnly = TRUE)
resp <- args[1]
k <- if (length(args) >= 2) as.integer(args[2]) else 5L
n_chains <- if (length(args) >= 3) as.integer(args[3]) else 8L
n_samples <- if (length(args) >= 4) as.integer(args[4]) else 250L
thin <- if (length(args) >= 5) as.integer(args[5]) else 100L
transient <- if (length(args) >= 6) as.integer(args[6]) else 2500L
set.seed(20261018)

d <- readRDS(phase1_inputs_file())
s <- d$samples
mem_cols <- if (k > 0) grep(sprintf("_MEM(%s)$", paste(seq_len(k), collapse = "|")), colnames(d$mem), value = TRUE) else character(0)
stopifnot(length(mem_cols) == 4 * k)
mem <- d$mem[, mem_cols, drop = FALSE]
colnames(mem) <- str_replace(mem_cols, "^(No|High)_(\\d)_MEM", "MEM_\\1\\2_")
xvars <- c("land_id", "seed", "didinium", "paramecium", "colpidium", "edge")
X <- cbind(d$env[, xvars], as.data.frame(mem))

if (resp == "pa") {
  Y <- d$Y_pa; distr <- "probit"
} else if (resp == "ab") {
  Y <- log(d$Y_ab); Y[!is.finite(Y)] <- NA; distr <- "normal"
} else stop("response must be pa or ab")

rl <- HmscRandomLevel(units = s$sample_id)
rl <- setPriors(rl, nfMax = 2, nfMin = 2)
m <- Hmsc(Y = Y, XData = X, XFormula = reformulate(c(xvars, colnames(mem))),
          studyDesign = data.frame(sample = factor(s$sample_id)),
          ranLevels = list(sample = rl), distr = distr)
t0 <- Sys.time()
m <- sampleMcmc(m, samples = n_samples, thin = thin, transient = transient,
                nChains = n_chains, nParallel = n_chains, verbose = 0)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
out_file <- sprintf("output/models/hmsc_mem%d_%s_s%d_t%d_tr%d_c%d%s.rds",
                    k, resp, n_samples, thin, transient, n_chains, phase1_tag())
saveRDS(m, out_file)
message(sprintf("Done: %s in %.1f min; WAIC = %.4f", out_file, mins, computeWAIC(m)))
