# Phase 1: integrated PSIS-LOO (leave-one-site-out) for the fitted Hmsc models -
# Plain PSIS-LOO conditions on the latent factors of the held-out site and
# fails at every site (section 30 of the plan). Following the integrated
# importance sampling of Li et al. (2016, Stat. Comput. 26:881-897), the
# predictive density of site i is integrated over its latent factors without
# using y_i:
#   p(y_i | theta) = int prod_j Phi(+-(x_i beta_j + eta_i lambda_j)) p(eta_i | .) d eta_i
# where p(eta_i | .) is N(0, 1) for non-spatial factors and, for spatial
# factors (kernel exp(-D / alpha), as in Hmsc), the Gaussian conditional of
# site i given the other sites' factor values in the same posterior draw.
# The integral is estimated by importance sampling with M common draws from
# a multivariate t proposal (df = 5) centred on the chain's posterior mean of
# eta_i, with 1.5 times its posterior sd (full data, so it covers the
# integrand); averaging prior draws instead gives a large MC error with ~500
# OTUs per site. PSIS is then applied to the integrated log-likelihood. This is the marginal
# (new-site) likelihood in the sense of Merkle et al. (2019, Psychometrika
# 84:802-829). The MC error is estimated from 4 batches of M / 4 draws.
# Usage: Rscript analysis/17_hmsc_loo_integrated.R [draws per chain] [M] <stub> [<stub> ...]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(loo)
})

args <- commandArgs(trailingOnly = TRUE)
n_per_chain <- as.integer(args[1])
M <- as.integer(args[2])
stubs <- args[-(1:2)]
out_dir <- "output/phase1/hmsc"
set.seed(20261017)
df_t <- 5
Z <- matrix(rnorm(M * 10), M, 10)  # common MC draws, shared by all models
W_t <- sqrt(df_t / rchisq(M, df_t))
batch <- rep(1:4, length.out = M)

log_mean_exp <- \(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }
# Log density of a multivariate t (df_t) with location mu and upper Cholesky
# factor L of the scale matrix, at the rows of x.
lmvt <- function(x, mu, L) {
  K <- length(mu)
  z <- t(backsolve(L, t(sweep(x, 2, mu)), transpose = TRUE))
  lgamma((df_t + K) / 2) - lgamma(df_t / 2) - K / 2 * log(df_t * pi) - sum(log(diag(L))) -
    (df_t + K) / 2 * log1p(rowSums(z^2) / df_t)
}

# Mean and sd of each site's factor value given the other sites, for one
# level in one draw (rows in unit order).
cond_moments <- function(eta, alpha_idx, rl, dist) {
  mu <- matrix(0, nrow(eta), ncol(eta))
  sdv <- matrix(1, nrow(eta), ncol(eta))
  if (is.null(rl$s)) return(list(mu = mu, sd = sdv))
  for (h in seq_len(ncol(eta))) {
    a <- rl$alphapw[alpha_idx[h], 1]
    if (a == 0) next
    Q <- chol2inv(chol(exp(-dist / a)))
    q <- diag(Q)
    mu[, h] <- eta[, h] - drop(Q %*% eta[, h]) / q
    sdv[, h] <- 1 / sqrt(q)
  }
  list(mu = mu, sd = sdv)
}

integrated_loglik <- function(m) {
  stopifnot(all(m$distr[, 1] == 2), all(map_int(m$rL, "xDim") == 0))
  Y <- m$Y
  sgn <- 2 * Y - 1
  obs <- !is.na(Y)
  dists <- map(seq_len(m$nr), \(r) if (is.null(m$rL[[r]]$s)) NULL else
    as.matrix(dist(m$rL[[r]]$s[levels(m$dfPi[, r]), , drop = FALSE])))
  keep <- map(m$postList, \(ch) round(seq(1, length(ch), length.out = n_per_chain)))
  draws <- unlist(map2(m$postList, keep, \(ch, k) ch[k]), recursive = FALSE)
  chain_id <- rep(seq_along(m$postList), each = n_per_chain)
  # Per-chain proposal: posterior mean and Cholesky factor of the covariance
  # of each site's factors (all draws of the chain, levels concatenated).
  props <- map(m$postList, \(ch) {
    eta_rows <- map(ch, \(p) do.call(cbind, map(seq_len(m$nr), \(r) p$Eta[[r]][m$Pi[, r], , drop = FALSE])))
    nf <- map_int(ch[[1]]$Eta, ncol)
    arr <- simplify2array(eta_rows)  # site x factor x draw
    list(mean = apply(arr, c(1, 2), mean),
         chol = map(seq_len(m$ny), \(i) chol(cov(t(matrix(arr[i, , ], nrow = sum(nf)))) + diag(1e-6, sum(nf)))),
         cols = split(seq_len(sum(nf)), rep(seq_len(m$nr), nf)))
  })
  ll <- matrix(NA_real_, length(draws), m$ny)
  mc_sd <- matrix(NA_real_, length(draws), m$ny)
  for (s in seq_along(draws)) {
    p <- draws[[s]]
    Fix <- m$X %*% p$Beta
    mom <- map(seq_len(m$nr), \(r) cond_moments(p$Eta[[r]], p$Alpha[[r]], m$rL[[r]], dists[[r]]))
    prop <- props[[chain_id[s]]]
    K <- ncol(prop$mean)
    for (i in seq_len(m$ny)) {
      # Proposal draws for all factors of site i (levels concatenated).
      L <- prop$chol[[i]] * 1.5
      eta <- sweep((Z[, 1:K, drop = FALSE] * W_t) %*% L, 2, prop$mean[i, ], "+")
      lq <- lmvt(eta, prop$mean[i, ], L)
      E <- matrix(Fix[i, ], M, m$ns, byrow = TRUE)
      lp_eta <- 0
      for (r in seq_len(m$nr)) {
        u <- m$Pi[i, r]
        e_r <- eta[, prop$cols[[r]], drop = FALSE]
        E <- E + e_r %*% p$Lambda[[r]]
        lp_eta <- lp_eta + rowSums(dnorm(sweep(sweep(e_r, 2, mom[[r]]$mu[u, ], "-"), 2,
                                               mom[[r]]$sd[u, ], "/"), log = TRUE)) -
          sum(log(mom[[r]]$sd[u, ]))
      }
      o <- obs[i, ]
      v <- rowSums(pnorm(sweep(E[, o, drop = FALSE], 2, sgn[i, o], "*"), log.p = TRUE)) +
        lp_eta - lq
      ll[s, i] <- log_mean_exp(v)
      mc_sd[s, i] <- sd(tapply(v, batch, log_mean_exp)) / 2
    }
  }
  list(ll = ll, chain_id = chain_id, mc_sd = mc_sd)
}

res <- map(stubs, \(stub) {
  t0 <- Sys.time()
  m <- readRDS(file.path("output/models", paste0(stub, ".rds")))
  il <- integrated_loglik(m)
  r_eff <- relative_eff(exp(il$ll), chain_id = il$chain_id)
  lo <- loo(il$ll, r_eff = r_eff)
  k <- lo$diagnostics$pareto_k
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  message(sprintf("%s: elpd_loo = %.1f (SE %.1f); k > 0.7 in %d of %d sites; MC sd median %.3f; %.1f min",
                  stub, lo$estimates["elpd_loo", 1], lo$estimates["elpd_loo", 2],
                  sum(k > 0.7), length(k), median(il$mc_sd), mins))
  list(loo = lo, ll = il$ll,
       summary = tibble(model = stub, n_draws = nrow(il$ll), M = M, n_sites = length(k),
                        elpd_loo = lo$estimates["elpd_loo", 1], se_elpd_loo = lo$estimates["elpd_loo", 2],
                        p_loo = lo$estimates["p_loo", 1],
                        k_le_0.5 = sum(k <= 0.5), k_0.5_0.7 = sum(k > 0.5 & k <= 0.7),
                        k_0.7_1 = sum(k > 0.7 & k <= 1), k_gt_1 = sum(k > 1), k_max = max(k),
                        mc_sd_median = median(il$mc_sd), mc_sd_q95 = quantile(il$mc_sd, 0.95),
                        minutes = mins))
})

tag <- sprintf("d%d_M%d", n_per_chain, M)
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
saveRDS(list(summary = summ, compare = cmp, loo = set_names(map(res, "loo"), stubs),
             ll = set_names(map(res, "ll"), stubs)),
        file.path(out_dir, sprintf("hmsc_iloo_%s.rds", tag)))
write_csv(summ, file.path(out_dir, sprintf("hmsc_iloo_%s_summary.csv", tag)))
if (!is.null(cmp)) write_csv(cmp, file.path(out_dir, sprintf("hmsc_iloo_%s_compare.csv", tag)))
print(summ, width = Inf)
print(cmp)
