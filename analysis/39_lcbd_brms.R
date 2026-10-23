# Thu Oct 22 20:15:45 2026 ------------------------------
# Phase 1b: what makes a patch compositionally unique? (LCBD) -----------------
# LCBD (Legendre & De Cáceres 2013) of each patch within its landscape, from
# Hellinger-transformed rarefied ASV counts, with a permutation test per
# patch. It does not depend on the Hmsc partition. Response: relative LCBD
# (LCBD x number of patches in the landscape, mean 1), modelled with a
# gamma regression (log link) in brms on the same predictors as the Hmsc
# occurrence model (seed, Didinium, Paramecium, Colpidium, edge; landscape as
# a fixed effect, four levels are too few for a group-level effect). A second
# model uses only the disturbed landscapes and adds patch age.
# Priors (log scale; continuous predictors standardised):
#   b ~ normal(0, 1); Intercept ~ student_t(3, 0, 2.5); shape ~ gamma(2, 0.1).
# Diagnostics: R-hat, bulk and tail ESS, divergent transitions, posterior
# predictive density overlay, and Moran's I of the posterior mean residuals
# within each landscape (rook neighbours, permutation test); no CAR term,
# because it was not identified in analysis/23.
# SCBD: contribution of each ASV to beta diversity in each landscape.
# Usage: PHASE1_DATA=asv Rscript analysis/39_lcbd_brms.R [cores]
# Output: output/phase1/extras_asv/lcbd_*.csv, output/figures/ppc_lcbd_*.png

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(adespatial)
  library(brms)
  library(posterior)
  library(spdep)
})
source("R/functions.R")
args <- commandArgs(trailingOnly = TRUE)
n_cores <- if (length(args)) as.integer(args[1]) else 4L
out_dir <- paste0("output/phase1/extras", phase1_tag())
fig_dir <- "output/figures"
set.seed(20261022)

d <- readRDS(phase1_inputs_file())
s <- d$samples
stopifnot(nrow(s) == nrow(d$env), identical(as.character(s$land_id), as.character(d$env$land_id)))
lands <- c("No_2", "No_3", "High_2", "High_3")
rar <- d$rarefied_counts[s$sample_id, ]
hel <- decostand(rar, "hellinger")

# 1. LCBD and SCBD per landscape ----------------------------------------------
bd <- map(set_names(lands), \(L) {
  i <- which(s$land_id == L)
  h <- hel[i, colSums(hel[i, ]) > 0]
  beta.div(h, method = "euclidean", nperm = 999)
})
lcbd <- imap_dfr(bd, \(b, L) {
  i <- which(s$land_id == L)
  tibble(sample_id = s$sample_id[i], LCBD = b$LCBD, LCBD_p = b$p.LCBD,
         LCBD_rel = b$LCBD * length(i), BDtotal = unname(b$beta["BDtotal"]))
}) |>
  left_join(bind_cols(transmute(s, sample_id, land_id, disturbance, x, y),
                      select(d$env, seed, didinium, paramecium, colpidium, edge, patch_age)),
            by = "sample_id") |>
  mutate(land_id = factor(land_id, lands),
         LCBD_p_holm = p.adjust(LCBD_p, "holm"), .by = land_id)
scbd <- imap_dfr(bd, \(b, L) tibble(land_id = L, asv = names(b$SCBD), SCBD = b$SCBD)) |>
  left_join(phase1_taxonomy() |> rename(asv = otu), by = "asv") |>
  group_by(land_id) |> slice_max(SCBD, n = 10) |> ungroup()
unique_tab <- lcbd |>
  summarise(n = n(), BDtotal = first(BDtotal), n_p05 = sum(LCBD_p < 0.05),
            n_holm05 = sum(LCBD_p_holm < 0.05), .by = c(land_id, disturbance))

# 2. Gamma regressions of relative LCBD ----------------------------------------
z <- \(v) as.numeric(scale(v))
priors <- c(prior(normal(0, 1), class = b),
            prior(student_t(3, 0, 2.5), class = Intercept),
            prior(gamma(2, 0.1), class = shape))
rhs <- "land_id + seed + didinium + paramecium + colpidium + edge"
sets <- list(
  all = list(data = lcbd, rhs = rhs),
  high = list(data = filter(lcbd, disturbance == "High") |>
                mutate(land_id = droplevels(land_id), patch_age_z = z(patch_age)),
              rhs = paste(rhs, "+ patch_age_z")))

coefs <- list(); diags <- list(); morans <- list()
for (set in names(sets)) {
  dat <- sets[[set]]$data
  fit <- brm(bf(as.formula(paste("LCBD_rel ~", sets[[set]]$rhs))), data = dat,
             family = Gamma(link = "log"), prior = priors,
             chains = 4, cores = n_cores, iter = 3000, warmup = 1500, seed = 20261022,
             control = list(adapt_delta = 0.95), backend = "cmdstanr", refresh = 0, silent = 2)
  sm <- summarise_draws(subset_draws(as_draws_df(fit), variable = "^(b_|shape$)", regex = TRUE),
                        "mean", ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk", "ess_tail")
  coefs[[set]] <- sm |> mutate(set = set, .before = 1)
  res <- residuals(fit)[, "Estimate"]
  morans[[set]] <- map_dfr(levels(dat$land_id), \(L) {
    i <- which(dat$land_id == L)
    lw <- nb2listw(dnearneigh(cbind(dat$x[i], dat$y[i]), 0, 1.01), style = "W")
    mt <- moran.mc(res[i], lw, nsim = 999)
    tibble(set = set, land_id = L, moran_I = unname(mt$statistic), p = mt$p.value)
  })
  np <- nuts_params(fit)
  diags[[set]] <- tibble(set = set, divergent = sum(np$Value[np$Parameter == "divergent__"]),
                         rhat_max = max(sm$rhat), ess_bulk_min = min(sm$ess_bulk),
                         ess_tail_min = min(sm$ess_tail))
  ggsave(file.path(fig_dir, sprintf("ppc_lcbd_%s%s.png", set, phase1_tag())),
         pp_check(fit, ndraws = 100) + ggtitle(paste("LCBD", set)), width = 5, height = 3.5, dpi = 120)
  saveRDS(fit, sprintf("output/models/lcbd_brms_%s%s.rds", set, phase1_tag()))
}

write_csv(lcbd, file.path(out_dir, "lcbd_sites.csv"))
write_csv(scbd, file.path(out_dir, "lcbd_scbd_top10.csv"))
write_csv(unique_tab, file.path(out_dir, "lcbd_unique_patches.csv"))
write_csv(bind_rows(coefs), file.path(out_dir, "lcbd_brms_coefs.csv"))
write_csv(bind_rows(diags), file.path(out_dir, "lcbd_brms_diagnostics.csv"))
write_csv(bind_rows(morans), file.path(out_dir, "lcbd_brms_moran.csv"))
print(unique_tab)
print(bind_rows(diags))
print(bind_rows(coefs) |> select(set, variable, mean, `2.5%`, `97.5%`, rhat), n = Inf)
print(bind_rows(morans))
print(select(scbd, land_id, asv, SCBD, family, genus) |> group_by(land_id) |> slice_head(n = 3))
