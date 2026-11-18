# Mon Nov 16 22:35:46 2026 ------------------------------
# Phase 1c: do bacteria explain part of the ciliate distribution? -------------
# Question raised by Catalina Cuellar-Gempeler (16/11/2026): the reverse of the
# occurrence models, with bacterial composition as a predictor of the week-6
# counts of the two bacterivorous ciliates (Paramecium, Colpidium), beyond
# the predictors of Livingston et al. (2017). Plan: docs/phase1_plan.md §63.
#
# Inference limit: bacteria and ciliates were sampled at the same time
# (week 6), so the association is symmetric and its direction cannot be
# identified; the ciliates were also inoculated with their stock-culture
# bacteria, and the 16S sample contains bacteria inside the ciliates. The
# result is an association that improves (or not) out-of-sample prediction,
# not a bottom-up effect.
#
# Response: week-6 count of each ciliate, hurdle negative binomial (log link
# for the count part, logit for the zero part), same predictors in both parts.
# Baseline: landscape (fixed, 4 levels), seed, Didinium (established, week 6),
# edge, inoculated ciliate (Paramecium / Colpidium / none) and the other
# ciliate (log1p week-6 count, standardised).
# Bacterial composition: first k axes of a PCA of the Hellinger-transformed
# rarefied ASV counts (2,000 reads per patch, all 1,405 ASVs), pooled over
# landscapes and standardised; unsupervised, so computing them on all
# patches does not leak the response into the cross-validation.
# Models per ciliate:
#   base        baseline
#   bact5       baseline + 5 bacterial axes                       (main test)
#   bact10      baseline + 10 bacterial axes                      (sensitivity)
#   bact5_noleg baseline + 5 axes computed without Legionellaceae (possible
#               ciliate symbionts / food-vacuole contents)        (sensitivity)
#   base_lag    baseline + log1p week-5 count of the same ciliate
#   bact5_lag   base_lag + 5 bacterial axes: do bacteria explain week-6 counts
#               beyond the population already present in week 5?  (sensitivity)
# Comparison: spatially blocked 4-fold CV (5 x 5 quadrants within each
# landscape, d$fold, as in the Hmsc CV), elpd difference to the baseline;
# Bayes R2 and the share of the baseline's unexplained variance captured by
# the axes, (R2_full - R2_base) / (1 - R2_base). Decision rule (fixed before
# the run): the bacteria explain part of the residual only if
# elpd_diff(bact5 - base) > 2 SE and the sign holds for bact5_noleg.
# Priors (continuous predictors standardised):
#   count part: b ~ normal(0, 1); Intercept ~ student_t(3, 0, 2.5)
#   zero part:  b ~ normal(0, 1.5); Intercept ~ logistic(0, 1)
#   shape ~ exponential(1)
# Diagnostics: R-hat, bulk/tail ESS, divergent transitions, posterior
# predictive checks (proportion of zeros, density of log1p counts) and
# Moran's I of the residuals within each landscape (rook neighbours).
# Usage: PHASE1_DATA=asv Rscript analysis/47_bacteria_to_ciliates.R [cores]
# Run time (estimate): 12 fits + 48 CV refits, about 30-60 min with 4 cores.
# Output: output/phase1/extras_asv/b2c_*.csv, output/figures/ppc_b2c_*.png,
#         output/models/b2c_*.rds

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(brms)
  library(posterior)
  library(bayesplot)
  library(loo)
  library(spdep)
  library(patchwork)
})
source("R/functions.R")
args <- commandArgs(trailingOnly = TRUE)
n_cores <- if (length(args)) as.integer(args[1]) else 4L
out_dir <- paste0("output/phase1/extras", phase1_tag())
fig_dir <- "output/figures"
seed <- 20261116
set.seed(seed)

d <- readRDS(phase1_inputs_file())
s <- d$samples
stopifnot(identical(s$sample_id, rownames(d$rarefied_counts)),
          identical(as.character(s$land_id), as.character(d$env$land_id)))
z <- \(v) as.numeric(scale(v))
lands <- c("No_2", "No_3", "High_2", "High_3")

# 1. Bacterial composition axes ------------------------------------------------
rar <- d$rarefied_counts
rar <- rar[, colSums(rar) > 0]
tax <- phase1_taxonomy() |> rename(asv = otu)
leg <- intersect(tax$asv[tax$family %in% "Legionellaceae"], colnames(rar))
pca_axes <- function(m, k, prefix) {
  p <- rda(decostand(m, "hellinger"))
  sc <- scores(p, display = "sites", choices = 1:k, scaling = 1)
  ev <- p$CA$eig / sum(p$CA$eig)
  list(axes = as_tibble(apply(sc, 2, z), .name_repair = \(x) paste0(prefix, seq_along(x))),
       var = tibble(axis = paste0(prefix, 1:k), var_share = ev[1:k]),
       load = scores(p, display = "species", choices = 1:k, scaling = 1))
}
pc_all <- pca_axes(rar, 10, "B")
pc_nl <- pca_axes(rar[, setdiff(colnames(rar), leg)], 5, "N")

dat <- tibble(sample_id = s$sample_id, land_id = factor(s$land_id, lands),
              x = s$x, y = s$y, fold = d$fold,
              para = as.integer(s$para_w6), colp = as.integer(s$colp_w6),
              para_z = z(log1p(s$para_w6)), colp_z = z(log1p(s$colp_w6)),
              para_lag = z(log1p(s$para_w5)), colp_lag = z(log1p(s$colp_w5)),
              seed = d$env$seed, didinium = d$env$didinium, edge = d$env$edge,
              inoc = factor(c("para", "colp", "none")[s$inoc_sp_code],
                            c("none", "para", "colp"))) |>
  bind_cols(pc_all$axes, pc_nl$axes)
stopifnot(!anyNA(dat))

# 2. Models ---------------------------------------------------------------------
b5 <- paste0("B", 1:5); b10 <- paste0("B", 1:10); n5 <- paste0("N", 1:5)
spec <- list(
  para = list(resp = "para", other = "colp_z", lag = "para_lag"),
  colp = list(resp = "colp", other = "para_z", lag = "colp_lag"))
model_terms <- \(sp) {
  base <- c("land_id", "seed", "didinium", "edge", "inoc", spec[[sp]]$other)
  list(base = base, bact5 = c(base, b5), bact10 = c(base, b10),
       bact5_noleg = c(base, n5), base_lag = c(base, spec[[sp]]$lag),
       bact5_lag = c(base, spec[[sp]]$lag, b5))
}
priors <- c(prior(normal(0, 1), class = b),
            prior(student_t(3, 0, 2.5), class = Intercept),
            prior(normal(0, 1.5), class = b, dpar = hu),
            prior(logistic(0, 1), class = Intercept, dpar = hu),
            prior(exponential(1), class = shape))

fits <- list(); kf <- list(); r2 <- list(); coefs <- list(); diags <- list(); morans <- list()
for (sp in names(spec)) for (m in names(model_terms(sp))) {
  id <- paste(sp, m, sep = "_")
  message(format(Sys.time()), "  fitting ", id)
  rhs <- paste(model_terms(sp)[[m]], collapse = " + ")
  f <- bf(as.formula(paste(spec[[sp]]$resp, "~", rhs)), as.formula(paste("hu ~", rhs)))
  fit <- brm(f, data = dat, family = hurdle_negbinomial(), prior = priors,
             chains = 4, cores = n_cores, iter = 3000, warmup = 1500, seed = seed,
             control = list(adapt_delta = 0.95), backend = "cmdstanr",
             refresh = 0, silent = 2)
  fits[[id]] <- fit
  saveRDS(fit, sprintf("output/models/b2c_%s%s.rds", id, phase1_tag()))

  kf[[id]] <- kfold(fit, folds = dat$fold, chains = 4, cores = n_cores, seed = seed)
  r2d <- bayes_R2(fit, summary = FALSE)[, 1]
  r2[[id]] <- tibble(species = sp, model = m, R2 = median(r2d),
                     R2_lo = quantile(r2d, 0.025), R2_hi = quantile(r2d, 0.975),
                     elpd_kfold = kf[[id]]$estimates["elpd_kfold", "Estimate"],
                     elpd_kfold_se = kf[[id]]$estimates["elpd_kfold", "SE"])

  sm <- summarise_draws(subset_draws(as_draws_df(fit), variable = "^(b_|shape$)", regex = TRUE),
                        "mean", ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk", "ess_tail")
  coefs[[id]] <- sm |> mutate(species = sp, model = m, .before = 1)
  np <- nuts_params(fit)
  diags[[id]] <- tibble(species = sp, model = m,
                        divergent = sum(np$Value[np$Parameter == "divergent__"]),
                        rhat_max = max(sm$rhat), ess_bulk_min = min(sm$ess_bulk),
                        ess_tail_min = min(sm$ess_tail))
  res <- residuals(fit, type = "pearson")[, "Estimate"]
  morans[[id]] <- map_dfr(lands, \(L) {
    i <- which(dat$land_id == L)
    lw <- nb2listw(dnearneigh(cbind(dat$x[i], dat$y[i]), 0, 1.01), style = "W")
    mt <- moran.mc(res[i], lw, nsim = 999)
    tibble(species = sp, model = m, land_id = L, moran_I = unname(mt$statistic), p = mt$p.value)
  })
}

# 3. Comparison with the baseline ----------------------------------------------
cmp <- map_dfr(names(spec), \(sp) {
  ref <- c(bact5 = "base", bact10 = "base", bact5_noleg = "base", bact5_lag = "base_lag")
  imap_dfr(ref, \(b, m) {
    pw <- kf[[paste(sp, m, sep = "_")]]$pointwise[, "elpd_kfold"] -
      kf[[paste(sp, b, sep = "_")]]$pointwise[, "elpd_kfold"]
    tibble(species = sp, model = m, reference = b,
           elpd_diff = sum(pw), elpd_diff_se = sqrt(length(pw)) * sd(pw))
  })
}) |>
  left_join(bind_rows(r2) |> select(species, model, R2), by = c("species", "model")) |>
  left_join(bind_rows(r2) |> select(species, reference = model, R2_ref = R2),
            by = c("species", "reference")) |>
  mutate(residual_share = (R2 - R2_ref) / (1 - R2_ref),
         supported = elpd_diff > 2 * elpd_diff_se)

# 4. What the axes are: ASVs most associated with each axis --------------------
axis_taxa <- map_dfr(1:5, \(k) {
  l <- pc_all$load[, k]
  tibble(axis = paste0("B", k), asv = names(l), loading = l) |>
    slice_max(abs(loading), n = 8)
}) |>
  left_join(select(tax, asv, family, genus), by = "asv") |>
  left_join(pc_all$var, by = "axis")

# 5. Posterior predictive checks of the main models ----------------------------
ppc_fig <- \(id) {
  fit <- fits[[id]]
  y <- fit$data[[1]]
  yrep <- posterior_predict(fit, ndraws = 200)
  (ppc_stat(y, yrep, stat = \(v) mean(v == 0)) + ggtitle(paste(id, "- proportion of zeros"))) +
    (ppc_dens_overlay(log1p(y), log1p(yrep[1:100, ])) + ggtitle("log1p counts"))
}
for (id in c("para_base", "para_bact5", "colp_base", "colp_bact5"))
  ggsave(file.path(fig_dir, sprintf("ppc_b2c_%s%s.png", id, phase1_tag())), ppc_fig(id),
         width = 9, height = 3.5, dpi = 120)

# 6. Write ------------------------------------------------------------------------
write_csv(cmp, file.path(out_dir, "b2c_comparison.csv"))
write_csv(bind_rows(r2), file.path(out_dir, "b2c_fit.csv"))
write_csv(bind_rows(coefs), file.path(out_dir, "b2c_coefs.csv"))
write_csv(bind_rows(diags), file.path(out_dir, "b2c_diagnostics.csv"))
write_csv(bind_rows(morans), file.path(out_dir, "b2c_moran.csv"))
write_csv(axis_taxa, file.path(out_dir, "b2c_axis_taxa.csv"))
write_csv(bind_rows(pc_all$var, pc_nl$var), file.path(out_dir, "b2c_axis_variance.csv"))

print(bind_rows(diags), n = Inf)
print(cmp, width = Inf)
print(bind_rows(coefs) |> filter(model == "bact5", str_detect(variable, "_B[0-9]")) |>
        select(species, variable, mean, `2.5%`, `97.5%`), n = Inf)
print(bind_rows(morans) |> filter(model %in% c("base", "bact5")), n = Inf)
message(format(Sys.time()), "  DONE analysis/47")
