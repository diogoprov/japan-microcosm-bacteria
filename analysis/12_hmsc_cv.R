# Phase 1: spatial-block cross-validation of the main Hmsc model ------------
# Refits the main model (nfMax = 3) on each training fold with the same MCMC
# settings and predicts the held-out quadrant of every landscape. Predictions
# use the fixed effects plus the spatial factor interpolated from the
# coordinates; the non-spatial factors are 0 at new sites.
# computePredictedValues() passes updater = list() to the refits, which turns
# on the joint Gamma-Eta update that sampleMcmc() disables by default; it made
# each fold ~100 times slower (section 32 of the plan), so the default is
# restored explicitly.
# Usage: Rscript analysis/12_hmsc_cv.R [model.rds]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/hmsc_model.R")

args <- commandArgs(trailingOnly = TRUE)
model_file <- if (length(args)) args[1] else
  "output/models/hmsc_m2_pa_s250_t100_tr2500_c4_nf3.rds"
m <- readRDS(model_file)
d <- readRDS("data/derived/phase1_inputs.rds")
stopifnot(identical(rownames(m$Y), d$samples$sample_id))
fold <- spatial_folds(d$samples)
print(table(fold, d$samples$land_id))
set.seed(20261016)

t0 <- Sys.time()
pred_cv <- computePredictedValues(m, partition = fold, expected = TRUE,
                                  nParallel = length(m$postList),
                                  updater = list(Gamma2 = FALSE, GammaEta = FALSE))
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

stub <- sub("\\.rds$", "", basename(model_file))
saveRDS(list(pred = pred_cv, fold = fold), sprintf("output/models/%s_cv4.rds", stub))

fit_cv <- evaluateModelFit(hM = m, predY = pred_cv)
pred_in <- computePredictedValues(m, expected = TRUE)
fit_in <- evaluateModelFit(hM = m, predY = pred_in)
by_otu <- tibble(otu = colnames(m$Y), prevalence = colMeans(m$Y),
                 AUC_in = fit_in$AUC, AUC_cv = fit_cv$AUC,
                 Tjur_in = fit_in$TjurR2, Tjur_cv = fit_cv$TjurR2)
summ <- by_otu |>
  summarise(across(c(AUC_in, AUC_cv, Tjur_in, Tjur_cv),
                   list(median = \(v) median(v, na.rm = TRUE),
                        q05 = \(v) quantile(v, 0.05, na.rm = TRUE),
                        q95 = \(v) quantile(v, 0.95, na.rm = TRUE))),
            prop_AUC_cv_gt_0.7 = mean(AUC_cv > 0.7, na.rm = TRUE))
out_dir <- "output/phase1/hmsc"
write_csv(by_otu, file.path(out_dir, paste0(stub, "_cv4_by_otu.csv")))
write_csv(summ, file.path(out_dir, paste0(stub, "_cv4_summary.csv")))
message(sprintf("CV done in %.1f min", mins))
print(summ, width = Inf)
