# Sun Dec 20 15:20:00 2026 ------------------------------
# Model checks requested by the reporting guidelines (plan section 66) --------
# Purpose: complete the checks that Davis & Kay (2023), Zuur & Ieno (2016)
# and the BARG (Kruschke 2021) ask for and that were missing for the main
# occurrence model, without refitting it:
#   1. Collinearity of the predictors of the occurrence model (Pearson r and
#      VIF), because Didinium suppresses Paramecium and both enter together.
#   2. Posterior predictive checks of the occurrence model (Hmsc), per
#      posterior mode: ASV prevalence and patch richness of replicated data
#      against the observed values.
#   3. Residuals of the occurrence model at the patch level: observed minus
#      expected richness, against each predictor and Moran's I within each
#      landscape (rook neighbours, 999 permutations, as in analysis/39).
#   4. Prior sensitivity of the brms models by power-scaling (priorsense;
#      Kallioinen et al. 2024): LCBD (39), prey of the cascade (28, refitted
#      here, the fits were not saved), H2 prey (48) and H3 (47). Not possible
#      for Hmsc (Gibbs sampler without log prior and with discrete prior
#      grids), whose priors are reported and justified instead.
#   5. Because 4 flagged a possible prior-likelihood conflict in the hurdle
#      models (including the zero part of the Didinium effect on Paramecium,
#      which enters path a of the cascade), the cascade and H2 prey models are
#      refitted with priors 2.5 times wider and the key quantities compared:
#      path a of the cascade and the neighbour coefficient of H2.
#   6. Because 3 found spatial autocorrelation left in the patch residuals,
#      the fixed effects of the main model are compared with those of the
#      model with explicit spatial predictors (5 MEMs per landscape,
#      analysis/27): Spearman correlation per predictor and number of ASVs
#      with posterior support > 0.95 in each model.
# Inputs: data/derived/phase1_inputs_asv.rds, output/models/<main stub>_mode{1,3}.rds,
#         output/models/{lcbd_brms,h2_prey,b2c}_*_asv.rds
# Outputs: output/phase1/extras_asv/checks_*.csv
# Usage: PHASE1_DATA=asv Rscript analysis/50_model_checks.R

# ⚙️ Settings ----
# ==============================================================================
n_cores <- 4         # daytime: at most 4 cores (CLAUDE.md)
thin_ppc <- 5        # keep every 5th posterior sample of each chain for the PPC
n_perm <- 999        # permutations for Moran's I
seed <- 20261220     # seed for the PPC draws, the permutations and the brms refit
modes <- c(1, 3)     # posterior modes with >= 2 chains (mode 2 is a single chain)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(brms)
  library(priorsense)
  library(spdep)
})
source("R/functions.R")
stopifnot(phase1_source() == "asv")
ts_msg <- \(...) message(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
set.seed(seed)

# 📁 Paths ----
# ==============================================================================
stub <- paste0("hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_phyloml_depth", phase1_tag())
out_dir <- paste0("output/phase1/extras", phase1_tag())
d <- readRDS(phase1_inputs_file())
X <- d$env |>
  select(land_id, seed, didinium, paramecium, colpidium, edge) |>
  mutate(log_depth = log(d$samples$depth_prok))

# 1. Collinearity ----
# ==============================================================================
num <- select(X, -land_id)
cors <- cor(num) |>
  as_tibble(rownames = "var1") |>
  pivot_longer(-var1, names_to = "var2", values_to = "r") |>
  filter(var1 < var2)
# VIF of each predictor regressed on all the others, landscape included as a factor.
vif <- map_dfr(names(num), \(v) {
  r2 <- summary(lm(reformulate(setdiff(names(X), v), v), data = X))$r.squared
  tibble(predictor = v, vif = 1 / (1 - r2))
})
write_csv(cors, file.path(out_dir, "checks_predictor_cor.csv"))
write_csv(vif, file.path(out_dir, "checks_predictor_vif.csv"))
ts_msg("📐 max |r| = ", round(max(abs(cors$r)), 2), "; max VIF = ", round(max(vif$vif), 2))

# 2-3. Posterior predictive checks and patch residuals of the occurrence model ----
# ==============================================================================
lw <- map(set_names(levels(d$samples$land_id)), \(L) {
  i <- which(d$samples$land_id == L)
  list(i = i, lw = nb2listw(dnearneigh(cbind(d$samples$x[i], d$samples$y[i]), 0, 1.01), style = "W"))
})
ppc <- list(); resid <- list()
for (k in modes) {
  m <- readRDS(sprintf("output/models/%s_mode%d.rds", stub, k))
  m$postList <- map(m$postList, \(ch) ch[seq(1, length(ch), by = thin_ppc)])
  Y <- m$Y
  yrep <- computePredictedValues(m, expected = FALSE)      # ny x ns x draws, 0/1
  pexp <- computePredictedValues(m, expected = TRUE)       # occurrence probabilities
  n_draws <- dim(yrep)[3]
  prev_rep <- apply(yrep, c(2, 3), mean)
  rich_rep <- apply(yrep, c(1, 3), sum)
  cover <- \(obs, rep) mean(obs >= apply(rep, 1, quantile, 0.025) & obs <= apply(rep, 1, quantile, 0.975))
  ppc[[k]] <- tibble(
    mode = k, n_chains = length(m$postList), n_draws = n_draws,
    asv_prevalence_coverage = cover(colMeans(Y), prev_rep),
    patch_richness_coverage = cover(rowSums(Y), rich_rep),
    richness_mean_obs = mean(rowSums(Y)), richness_mean_rep = mean(colMeans(rich_rep)),
    richness_sd_obs = sd(rowSums(Y)), richness_sd_rep = mean(apply(rich_rep, 2, sd)),
    richness_sd_p = mean(apply(rich_rep, 2, sd) >= sd(rowSums(Y))))
  res <- rowSums(Y) - rowSums(apply(pexp, c(1, 2), mean))
  resid[[k]] <- bind_rows(
    map_dfr(names(num), \(v) tibble(mode = k, check = paste("r with", v), land_id = "all",
                                    value = cor(res, num[[v]]), p = cor.test(res, num[[v]])$p.value)),
    imap_dfr(lw, \(w, L) {
      mt <- moran.mc(res[w$i], w$lw, nsim = n_perm)
      tibble(mode = k, check = "Moran's I", land_id = L, value = unname(mt$statistic), p = mt$p.value)
    }))
  ts_msg("🔍 mode ", k, ": ", n_draws, " draws; prevalence coverage ", round(ppc[[k]]$asv_prevalence_coverage, 3),
         "; richness coverage ", round(ppc[[k]]$patch_richness_coverage, 3))
  rm(m, yrep, pexp); gc()
}
fit_sum <- map_dfr(modes, \(k) {
  f <- read_csv(sprintf("output/phase1/hmsc/%s_mode%d_fit_by_otu.csv", stub, k), show_col_types = FALSE)
  tibble(mode = k, auc_mean = mean(f$AUC, na.rm = TRUE), auc_min = min(f$AUC, na.rm = TRUE),
         tjur_mean = mean(f$TjurR2, na.rm = TRUE), n_asv = nrow(f))
})
write_csv(left_join(bind_rows(ppc), fit_sum, by = "mode"), file.path(out_dir, "checks_hmsc_ppc.csv"))
write_csv(bind_rows(resid), file.path(out_dir, "checks_hmsc_residuals.csv"))

# 4. Prior sensitivity of the brms models (power-scaling) ----
# ==============================================================================
# Cascade prey models: same specification and seed as analysis/28.
dat <- d$samples |>
  transmute(sample_id, land_id, paramecium, colpidium) |>
  bind_cols(select(d$env, seed, didinium, edge))
priors <- c(prior(normal(0, 1), class = b),
            prior(student_t(3, 0, 2.5), class = Intercept),
            prior(normal(0, 1), class = b, dpar = hu),
            prior(student_t(3, 0, 2.5), class = Intercept, dpar = hu),
            prior(gamma(2, 0.1), class = shape))
cascade <- map(set_names(c("paramecium", "colpidium")), \(p) {
  brm(bf(reformulate(c("didinium", "land_id", "seed", "edge"), p), hu ~ didinium + land_id + seed + edge),
      data = dat, family = hurdle_negbinomial(), prior = priors, chains = 4, cores = n_cores,
      iter = 2000, warmup = 1000, seed = 20261018, refresh = 0, silent = 2)
})
fits <- c(set_names(cascade, paste0("cascade_prey_", names(cascade))),
          map(set_names(c("lcbd_brms_all", "lcbd_brms_high", "h2_prey_para", "h2_prey_colp",
                          "b2c_para_base", "b2c_para_bact5", "b2c_colp_base", "b2c_colp_bact5")),
              \(n) readRDS(sprintf("output/models/%s%s.rds", n, phase1_tag()))))
sens <- imap_dfr(fits, \(f, n) {
  ps <- powerscale_sensitivity(f, variable = grep("^b_", variables(f), value = TRUE))
  as_tibble(ps) |> mutate(model = n, .before = 1)
})
write_csv(sens, file.path(out_dir, "checks_priorsense.csv"))
print(count(sens, model, diagnosis))

# 5. Refit with wider priors: does anything that is reported change? ----
# ==============================================================================
wide_sd <- 2.5       # prior SD of the coefficients in the wide variant (main: 1, 1.5 in the zero part of H2)
zpar <- map(set_names(names(cascade)), \(p) c(m = mean(log1p(dat[[p]])), s = sd(log1p(dat[[p]]))))
path_a <- \(f, p) {
  z <- \(nd) (log1p(posterior_predict(f, newdata = nd)) - zpar[[p]][["m"]]) / zpar[[p]][["s"]]
  a <- rowMeans(z(mutate(dat, didinium = 1)) - z(mutate(dat, didinium = 0)))
  c(mean = mean(a), lower = unname(quantile(a, 0.025)), upper = unname(quantile(a, 0.975)))
}
wide_priors <- c(set_prior(sprintf("normal(0, %s)", wide_sd), class = "b"),
                 set_prior(sprintf("normal(0, %s)", wide_sd), class = "b", dpar = "hu"))
set.seed(seed)
cmp_cascade <- imap_dfr(cascade, \(f, p) {
  fw <- update(f, prior = c(wide_priors, prior(student_t(3, 0, 2.5), class = Intercept),
                             prior(student_t(3, 0, 2.5), class = Intercept, dpar = hu),
                             prior(gamma(2, 0.1), class = shape)), cores = n_cores,
               seed = 20261018, refresh = 0, silent = 2)
  bind_rows(tibble(model = paste0("cascade_prey_", p), quantity = "path a", prior = "main", !!!path_a(f, p)),
            tibble(model = paste0("cascade_prey_", p), quantity = "path a", prior = "wide", !!!path_a(fw, p)))
})
cmp_h2 <- map_dfr(c("h2_prey_para", "h2_prey_colp"), \(n) {
  f <- fits[[n]]
  # Other priors as in analysis/48.
  fw <- update(f, prior = c(wide_priors, prior(student_t(3, 0, 2.5), class = Intercept),
                            prior(logistic(0, 1), class = Intercept, dpar = hu),
                            prior(exponential(1), class = shape)),
               cores = n_cores, seed = seed, refresh = 0, silent = 2)
  map_dfr(list(main = f, wide = fw), \(x) {
    fx <- fixef(x)
    tibble(quantity = c("b_nb_z", "b_hu_nb_z"), mean = fx[c("nb_z", "hu_nb_z"), "Estimate"],
           lower = fx[c("nb_z", "hu_nb_z"), "Q2.5"], upper = fx[c("nb_z", "hu_nb_z"), "Q97.5"])
  }, .id = "prior") |> mutate(model = n, .before = 1)
})
write_csv(bind_rows(cmp_cascade, cmp_h2), file.path(out_dir, "checks_wide_priors.csv"))
print(bind_rows(cmp_cascade, cmp_h2))

# 6. Fixed effects with and without explicit spatial predictors ----
# ==============================================================================
bm <- read_csv(sprintf("output/phase1/hmsc/%s_mode1_beta_by_otu.csv", stub), show_col_types = FALSE)
bs <- read_csv(sprintf("output/phase1/hmsc/hmsc_mem5_pa_s250_t100_tr2500_c8%s_beta_by_otu.csv", phase1_tag()),
               show_col_types = FALSE)
cmp_mem <- inner_join(bm, bs, by = c("term", "otu"), suffix = c("_main", "_mem")) |>
  filter(term %in% c("seed", "didinium", "paramecium", "colpidium", "edge")) |>
  group_by(term) |>
  summarise(n_asv = n(), spearman = cor(mean_main, mean_mem, method = "spearman"),
            n_supported_main = sum(support_main > 0.95 | support_main < 0.05),
            n_supported_mem = sum(support_mem > 0.95 | support_mem < 0.05),
            same_sign_if_supported_main = mean(sign(mean_main[support_main > 0.95 | support_main < 0.05]) ==
                                                 sign(mean_mem[support_main > 0.95 | support_main < 0.05])))
write_csv(cmp_mem, file.path(out_dir, "checks_fixed_effects_vs_mem.csv"))
print(cmp_mem)
ts_msg("✅ done")
