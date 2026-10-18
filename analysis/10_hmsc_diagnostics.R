# Phase 1: convergence and fit diagnostics for a fitted Hmsc model ----------
# Potential scale reduction factor (R-hat) and effective sample size for the
# fixed effects (Beta) and a random subset of residual associations (Omega),
# the number of latent factors, and explanatory fit (AUC, Tjur R2). No
# ecological interpretation here.
# Usage: Rscript analysis/10_hmsc_diagnostics.R <model.rds>

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(coda)
})

args <- commandArgs(trailingOnly = TRUE)
model_file <- args[1]
m <- readRDS(model_file)
stub <- sub("\\.rds$", "", basename(model_file))
out_dir <- "output/phase1/hmsc"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261015)

post <- convertToCodaObject(m, spNamesNumbers = c(FALSE, TRUE),
                            covNamesNumbers = c(TRUE, FALSE))
conv <- function(mc, label) {
  tibble(parameter = label,
         rhat = gelman.diag(mc, multivariate = FALSE)$psrf[, 1],
         ess = effectiveSize(mc))
}
beta <- conv(post$Beta, "Beta")
# Residual associations and spatial scales, for every random level.
omega <- map_dfr(seq_along(post$Omega), \(l) {
  om <- post$Omega[[l]]
  keep <- sample(ncol(om[[1]]), min(1000, ncol(om[[1]])))
  conv(as.mcmc.list(lapply(om, \(x) x[, keep])),
       sprintf("Omega %s (1000 random pairs)", m$rLNames[l]))
})
# Spatial scale of each latent factor (spatial levels only); constant
# (non-varying) factors give NaN.
alpha <- map_dfr(seq_along(m$rL), \(l) {
  if (is.null(m$rL[[l]]$s) || l > length(post$Alpha)) return(NULL)
  conv(post$Alpha[[l]], sprintf("Alpha %s (spatial scale per factor)", m$rLNames[l]))
})

summ <- bind_rows(beta, omega, alpha) |>
  group_by(parameter) |>
  summarise(n = n(),
            n_nan = sum(is.na(rhat)),
            rhat_median = median(rhat, na.rm = TRUE), rhat_q95 = quantile(rhat, 0.95, na.rm = TRUE),
            rhat_max = max(rhat, na.rm = TRUE), prop_rhat_gt_1.1 = mean(rhat > 1.1, na.rm = TRUE),
            ess_median = median(ess), ess_q05 = quantile(ess, 0.05),
            ess_min = min(ess), .groups = "drop")

n_factors <- map_dfr(seq_along(m$postList), \(ch) map_dfr(seq_along(m$rL), \(l)
  tibble(chain = ch, level = m$rLNames[l],
         nf = map_int(m$postList[[ch]], \(p) ncol(p$Eta[[l]]))))) |>
  count(chain, level, nf)

pred <- computePredictedValues(m, expected = TRUE)
fit <- evaluateModelFit(hM = m, predY = pred)
fit_df <- as_tibble(fit) |> mutate(otu = colnames(m$Y), prevalence = if (anyNA(m$Y)) colMeans(!is.na(m$Y)) else colMeans(m$Y))
fit_summ <- fit_df |>
  summarise(across(any_of(c("AUC", "TjurR2", "RMSE", "R2")), list(median = median, q05 = \(v) quantile(v, 0.05),
                                         q95 = \(v) quantile(v, 0.95)), .names = "{.col}_{.fn}"))

priors <- tibble(
  parameter = c("Beta (fixed effects)", "Gamma (trait effects)", "V (residual cov. of Beta)",
                "Latent factors: nu, a1, b1, a2, b2", "Spatial scale alpha"),
  setting = c("Multivariate normal, mean from Gamma, cov. V", paste("mean 0, var", unique(diag(m$UGamma))[1]),
              paste("Inverse Wishart, df =", m$f0),
              paste(m$rL[[1]]$nu, m$rL[[1]]$a1, m$rL[[1]]$b1, m$rL[[1]]$a2, m$rL[[1]]$b2, sep = ", "),
              "Hmsc default discrete prior (alphapw)"))

write_csv(summ, file.path(out_dir, paste0(stub, "_convergence.csv")))
write_csv(fit_df, file.path(out_dir, paste0(stub, "_fit_by_otu.csv")))
saveRDS(list(convergence = summ, beta = beta, omega = omega, alpha = alpha, n_factors = n_factors,
             fit = fit_df, fit_summary = fit_summ, priors = priors),
        file.path(out_dir, paste0(stub, "_diagnostics.rds")))

print(summ, width = Inf)
print(n_factors)
print(fit_summ, width = Inf)
print(priors)
