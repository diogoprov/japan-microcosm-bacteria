# Phase 1: Bayesian beta regressions of the site-level shares (Q4) -----------
# Response: the posterior-mean share of each patch (fixed, spatial,
# non-spatial) from analysis/11 for the main model, one model per share.
# Predictors (standardised): seed, Didinium, edge, LCBD, richness,
# environmental and spatial distinctiveness (analysis/22), with landscape as
# a fixed effect (four levels are too few for a group-level effect). A proper
# CAR term on the rook lattice (landscapes not connected) absorbs the
# spatial dependence among patches. A second set of models uses only the
# disturbed landscapes and adds patch age.
# Priors (logit scale; continuous predictors standardised):
#   b ~ normal(0, 1); Intercept ~ student_t(3, 0, 2.5); phi ~ gamma(2, 0.1);
#   sdcar ~ exponential(1); car ~ uniform(0, 1) (spatial dependence).
# Diagnostics: R-hat, bulk and tail ESS, divergent transitions, and a
# posterior predictive density overlay per model.
# The shares are posterior means, so their uncertainty is not propagated.
# The proper CAR ("escar") mixed poorly (E-BFMI < 0.3, R-hat up to 1.3 for
# sdcar and phi), so the default is the non-centred intrinsic CAR ("icar");
# the landscape fixed effects absorb the means of the four unconnected
# lattices. ICAR was worse (sdcar collapsing to ~0, every transition at the
# maximum tree depth): in both forms the CAR term is not identified against
# the beta precision phi. The default is therefore no CAR term ("none"), and
# the residual spatial dependence is checked with Moran's I of the posterior
# mean residuals within each landscape (rook neighbours, permutation test).
# Usage: Rscript analysis/23_site_shares_brms.R [cores] [none|escar|icar]

suppressPackageStartupMessages({
  library(tidyverse)
  library(brms)
  library(posterior)
  library(spdep)
})
args <- commandArgs(trailingOnly = TRUE)
n_cores <- if (length(args)) as.integer(args[1]) else 2L
car_type <- if (length(args) >= 2) args[2] else "none"
out_dir <- "output/phase1/extras"
fig_dir <- "output/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20261018)

z <- \(v) as.numeric(scale(v))
sites <- read_csv(file.path(out_dir, "sites_with_descriptors.csv"), show_col_types = FALSE) |>
  mutate(land_id = factor(land_id, c("No_2", "No_3", "High_2", "High_3")),
         across(c(LCBD, richness, env_distinct, space_distinct), z, .names = "{.col}_z"),
         across(c(fixed, spatial, nonspatial), \(v) pmin(pmax(v, 1e-4), 1 - 1e-4)))

adjacency <- function(dat) {
  xy <- cbind(dat$x + (as.integer(dat$land_id) - 1) * 100, dat$y)
  W <- nb2mat(dnearneigh(xy, 0, 1.01), style = "B")
  dimnames(W) <- list(dat$sample_id, dat$sample_id)
  W
}

priors <- c(prior(normal(0, 1), class = b),
            prior(student_t(3, 0, 2.5), class = Intercept),
            prior(gamma(2, 0.1), class = phi))
if (car_type != "none") priors <- c(priors, prior(exponential(1), class = sdcar))
if (car_type == "escar") priors <- c(priors, prior(uniform(0, 1), class = car, lb = 0, ub = 1))

rhs_all <- "land_id + seed + didinium + edge + LCBD_z + richness_z + env_distinct_z + space_distinct_z"
sets <- list(
  all = list(data = sites, rhs = rhs_all),
  high = list(data = filter(sites, disturbance == "High") |>
                mutate(land_id = droplevels(land_id), patch_age_z = z(patch_age)),
              rhs = paste(rhs_all, "+ patch_age_z")))

fits <- list(); coefs <- list(); diags <- list(); morans <- list()
for (set in names(sets)) for (y in c("fixed", "spatial", "nonspatial")) {
  dat <- sets[[set]]$data
  W <- adjacency(dat)
  f <- if (car_type == "none") bf(as.formula(sprintf("%s ~ %s", y, sets[[set]]$rhs))) else
    bf(as.formula(sprintf("%s ~ %s + car(W, gr = sample_id, type = '%s')", y, sets[[set]]$rhs, car_type)))
  fit <- brm(f, data = dat, data2 = if (car_type == "none") NULL else list(W = W), family = Beta(), prior = priors,
             chains = 4, cores = n_cores, iter = 3000, warmup = 1500, seed = 20261018,
             control = list(adapt_delta = 0.95), backend = "cmdstanr", refresh = 0, silent = 2)
  key <- paste(set, y, car_type, sep = "_")
  fits[[key]] <- fit
  dr <- as_draws_df(fit)
  sm <- summarise_draws(subset_draws(dr, variable = "^(b_|phi$|car$|sdcar$)", regex = TRUE),
                        "mean", ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk", "ess_tail")
  coefs[[key]] <- sm |> mutate(set = set, share = y, .before = 1)
  # Moran's I of the posterior mean residuals within each landscape.
  res <- residuals(fit)[, "Estimate"]
  moran <- map_dfr(levels(droplevels(dat$land_id)), \(L) {
    i <- which(dat$land_id == L)
    lw <- nb2listw(dnearneigh(cbind(dat$x[i], dat$y[i]), 0, 1.01), style = "W")
    mt <- moran.mc(res[i], lw, nsim = 999)
    tibble(land_id = L, moran_I = unname(mt$statistic), p = mt$p.value)
  })
  morans[[key]] <- moran |> mutate(set = set, share = y, .before = 1)
  np <- nuts_params(fit)
  diags[[key]] <- tibble(set = set, share = y,
                         divergent = sum(np$Value[np$Parameter == "divergent__"]),
                         rhat_max = max(sm$rhat), ess_bulk_min = min(sm$ess_bulk),
                         ess_tail_min = min(sm$ess_tail))
  ggsave(file.path(fig_dir, sprintf("ppc_site_share_%s.png", key)),
         pp_check(fit, ndraws = 100) + ggtitle(key), width = 5, height = 3.5, dpi = 120)
  message(sprintf("%s: rhat max %.3f, ESS bulk min %.0f, divergences %d", key,
                  diags[[key]]$rhat_max, diags[[key]]$ess_bulk_min, diags[[key]]$divergent))
}

coef_tab <- bind_rows(coefs)
diag_tab <- bind_rows(diags)
saveRDS(fits, sprintf("output/models/site_shares_brms_%s.rds", car_type))
write_csv(coef_tab, file.path(out_dir, sprintf("site_shares_brms_coefs_%s.csv", car_type)))
write_csv(diag_tab, file.path(out_dir, sprintf("site_shares_brms_diagnostics_%s.csv", car_type)))
write_csv(bind_rows(morans), file.path(out_dir, sprintf("site_shares_brms_moran_%s.csv", car_type)))
print(diag_tab, width = Inf)
print(bind_rows(morans), n = Inf)
print(filter(coef_tab, !str_detect(variable, "Intercept|land_id")), n = Inf, width = Inf)
