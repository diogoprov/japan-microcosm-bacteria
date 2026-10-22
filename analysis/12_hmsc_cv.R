# Phase 1: spatial-block cross-validation of the main Hmsc model ------------
# Refits the main model (nfMax = 3) on each training fold with the same MCMC
# settings and predicts the held-out quadrant of every landscape. Predictions
# use the fixed effects plus the spatial factor interpolated from the
# coordinates; the non-spatial factors are 0 at new sites.
# computePredictedValues() passes updater = list() to the refits, which turns
# on the joint Gamma-Eta update that sampleMcmc() disables by default; it made
# each fold ~100 times slower (section 32 of the plan), so the default is
# restored explicitly.
# An optional second argument uses only the first n chains (fewer cores per
# refit). For a normal response (abundance conditional on presence) the fit
# metrics are RMSE and R2 over the observed cells instead of AUC and Tjur R2.
# An optional third argument "random" assigns sites to 4 folds at random
# within each landscape (interpolation) instead of the quadrants
# (extrapolation); outputs then use the tag "cvr4" instead of "cv4".
# Usage: Rscript analysis/12_hmsc_cv.R [model.rds] [n chains] [block|random]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/hmsc_model.R")
source("R/functions.R")

args <- commandArgs(trailingOnly = TRUE)
model_file <- if (length(args)) args[1] else
  "output/models/hmsc_m2_pa_s250_t100_tr2500_c4_nf3.rds"
m <- readRDS(model_file)
if (length(args) >= 2) m$postList <- m$postList[seq_len(as.integer(args[2]))]
d <- readRDS(phase1_inputs_file())
stopifnot(identical(rownames(m$Y), d$samples$sample_id))
folds <- if (length(args) >= 3) args[3] else "block"
tag <- if (folds == "random") "cvr4" else "cv4"
set.seed(20261016)
fold <- if (folds == "random") {
  ave(seq_len(nrow(d$samples)), d$samples$land_id, FUN = \(i) sample(rep(1:4, length.out = length(i))))
} else spatial_folds(d$samples)
print(table(fold, d$samples$land_id))

t0 <- Sys.time()
pred_cv <- computePredictedValues(m, partition = fold, expected = TRUE,
                                  nParallel = length(m$postList),
                                  updater = list(Gamma2 = FALSE, GammaEta = FALSE))
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

stub <- sub("\\.rds$", "", basename(model_file))
saveRDS(list(pred = pred_cv, fold = fold), sprintf("output/models/%s_%s.rds", stub, tag))

fit_cv <- evaluateModelFit(hM = m, predY = pred_cv)
pred_in <- computePredictedValues(m, expected = TRUE)
fit_in <- evaluateModelFit(hM = m, predY = pred_in)
metrics <- if (!is.null(fit_cv$AUC)) c(AUC = "AUC", Tjur = "TjurR2") else c(RMSE = "RMSE", R2 = "R2")
by_otu <- tibble(otu = colnames(m$Y),
                 prevalence = if (anyNA(m$Y)) colMeans(!is.na(m$Y)) else colMeans(m$Y))
for (k in names(metrics)) {
  by_otu[[paste0(k, "_in")]] <- fit_in[[metrics[[k]]]]
  by_otu[[paste0(k, "_cv")]] <- fit_cv[[metrics[[k]]]]
}
summ <- by_otu |>
  summarise(across(-c(otu, prevalence),
                   list(median = \(v) median(v, na.rm = TRUE),
                        q05 = \(v) quantile(v, 0.05, na.rm = TRUE),
                        q95 = \(v) quantile(v, 0.95, na.rm = TRUE))))
out_dir <- "output/phase1/hmsc"
write_csv(by_otu, file.path(out_dir, paste0(stub, "_", tag, "_by_otu.csv")))
write_csv(summ, file.path(out_dir, paste0(stub, "_", tag, "_summary.csv")))
message(sprintf("CV done in %.1f min", mins))
print(summ, width = Inf)
