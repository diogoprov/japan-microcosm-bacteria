# Phase 1: PSIS-LOO for the fitted Hmsc models ---------------------------------
# Hmsc::computeWAIC() returns the mean per sampling unit, and conditions on the
# site-level latent factors. Here the pointwise log-likelihood (posterior draw x
# sampling unit, summed over OTUs; probit) is rebuilt from the saved posteriors
# and passed to loo::loo() with chain-wise relative efficiencies, giving
# elpd_loo, Pareto k diagnostics and differences with standard errors. WAIC is
# recomputed on the total scale from the same matrix. No refitting.
# Usage: Rscript analysis/16_hmsc_loo.R <model stub> [<model stub> ...]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(loo)
})

stubs <- commandArgs(trailingOnly = TRUE)
out_dir <- "output/phase1/hmsc"

# Log-likelihood of each sampling unit for every posterior draw.
site_loglik <- function(m) {
  Y <- m$Y
  obs <- !is.na(Y)
  draws <- unlist(m$postList, recursive = FALSE)
  ll <- matrix(NA_real_, length(draws), m$ny)
  for (s in seq_along(draws)) {
    p <- draws[[s]]
    E <- m$X %*% p$Beta
    for (r in seq_len(m$nr)) E <- E + p$Eta[[r]][m$Pi[, r], , drop = FALSE] %*% p$Lambda[[r]]
    lp <- ifelse(Y == 1, pnorm(E, log.p = TRUE), pnorm(E, lower.tail = FALSE, log.p = TRUE))
    ll[s, ] <- rowSums(lp * obs, na.rm = TRUE)
  }
  ll
}

res <- map(stubs, \(stub) {
  m <- readRDS(file.path("output/models", paste0(stub, ".rds")))
  stopifnot(all(m$distr[, 1] == 2), all(map_int(m$rL, "xDim") == 0))
  ll <- site_loglik(m)
  chain_id <- rep(seq_along(m$postList), lengths(m$postList))
  r_eff <- relative_eff(exp(ll), chain_id = chain_id)
  lo <- loo(ll, r_eff = r_eff)
  wa <- suppressWarnings(waic(ll))
  k <- lo$diagnostics$pareto_k
  message(sprintf("%s: elpd_loo = %.1f (SE %.1f); k > 0.7 in %d of %d units",
                  stub, lo$estimates["elpd_loo", 1], lo$estimates["elpd_loo", 2],
                  sum(k > 0.7), length(k)))
  list(stub = stub, loo = lo,
       summary = tibble(model = stub, n_units = length(k),
                        elpd_loo = lo$estimates["elpd_loo", 1], se_elpd_loo = lo$estimates["elpd_loo", 2],
                        p_loo = lo$estimates["p_loo", 1],
                        k_le_0.5 = sum(k <= 0.5), k_0.5_0.7 = sum(k > 0.5 & k <= 0.7),
                        k_0.7_1 = sum(k > 0.7 & k <= 1), k_gt_1 = sum(k > 1), k_max = max(k),
                        waic_total = wa$estimates["waic", 1], p_waic = wa$estimates["p_waic", 1],
                        hmsc_waic_mean = computeWAIC(m)))
})

summ <- map_dfr(res, "summary")
# Differences from the best model, with SE from the pointwise differences
# (loo_compare() drops the model names here).
cmp <- if (length(res) > 1) {
  pw <- map(res, \(x) x$loo$pointwise[, "elpd_loo"])
  best <- which.max(map_dbl(pw, sum))
  tibble(model = stubs,
         elpd_diff = map_dbl(pw, \(v) sum(v - pw[[best]])),
         se_diff = map_dbl(pw, \(v) sqrt(length(v)) * sd(v - pw[[best]]))) |>
    arrange(desc(elpd_diff))
} else NULL
saveRDS(list(summary = summ, compare = cmp, loo = set_names(map(res, "loo"), stubs)),
        file.path(out_dir, "hmsc_loo.rds"))
write_csv(summ, file.path(out_dir, "hmsc_loo_summary.csv"))
if (!is.null(cmp)) write_csv(cmp, file.path(out_dir, "hmsc_loo_compare.csv"))
print(summ, width = Inf)
print(cmp)
