# Phase 1: cascade on the latent scale (Q1) — product of path coefficients --
# The difference-of-coefficients test (analysis/20) is not collapsible in a
# probit model. Here the indirect effect of Didinium on each OTU is the
# product of two paths:
#   a_k   Didinium -> prey k, on the scale of the Hmsc covariate
#         (standardised log1p count): the average over patches of
#         E[z_k | Didinium = 1] - E[z_k | Didinium = 0], from a hurdle
#         negative binomial model of the prey counts (brms; posterior
#         predictive draws, because log1p is non-linear);
#   b_jk  prey k -> OTU j, the prey coefficients of the two-level Hmsc model
#         with prey (16 chains, all modes pooled; the fixed effects agree
#         across modes).
# Because the Hmsc linear predictor is linear in the prey covariates, the
# indirect effect on the latent scale is sum_k a_k b_jk, and the total effect
# is the direct Didinium coefficient plus it. The two stages are fitted
# separately (modular): their draws are paired at random, which assumes
# posterior independence between the prey model and the bacterial model.
# Prey models: count ~ Didinium + landscape + seed + edge, for both the count
# and the hurdle (zero) part.
# Priors (log and logit scales; predictors are 0/1 dummies):
#   b ~ normal(0, 1); Intercept ~ student_t(3, 0, 2.5) (both parts);
#   shape ~ gamma(2, 0.1).
# Diagnostics: R-hat, bulk and tail ESS, divergent transitions, and
# posterior predictive checks of the proportion of zeros and of the
# distribution of log1p counts.
# Usage: Rscript analysis/28_cascade_paths.R [cores = 4] [phylo|nophylo]

suppressPackageStartupMessages({
  library(tidyverse)
  library(brms)
  library(posterior)
  library(Hmsc)
})
args <- commandArgs(trailingOnly = TRUE)
n_cores <- if (length(args)) as.integer(args[1]) else 4L
source("R/functions.R")
out_dir <- paste0("output/phase1/extras", phase1_tag())
fig_dir <- "output/figures"
# Path b comes from the main model, which since 2026-10-23 is the
# phylogenetic one (analysis/42-43); "nophylo" uses the model without
# phylogeny and writes its outputs with the suffix _nophylo (supplement).
variant <- if (length(args) >= 2) args[2] else "phylo"
# "depth": the phylogenetic model with log sequencing depth (plan section 61).
hmsc_stub <- paste0("hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12",
                    switch(variant, phylo = "_phyloml", depth = "_phyloml_depth", nophylo = ""),
                    phase1_tag())
sfx <- switch(variant, phylo = "", depth = "_depth", nophylo = "_nophylo")
set.seed(20261018)

d <- readRDS(phase1_inputs_file())
dat <- d$samples |>
  transmute(sample_id, land_id, paramecium, colpidium) |>
  bind_cols(select(d$env, seed, didinium, edge))
prey <- c("paramecium", "colpidium")
# Scale of the Hmsc covariate (analysis/04): z = (log1p(count) - m) / s.
zpar <- map(set_names(prey), \(p) c(m = mean(log1p(dat[[p]])), s = sd(log1p(dat[[p]]))))

priors <- c(prior(normal(0, 1), class = b),
            prior(student_t(3, 0, 2.5), class = Intercept),
            prior(normal(0, 1), class = b, dpar = hu),
            prior(student_t(3, 0, 2.5), class = Intercept, dpar = hu),
            prior(gamma(2, 0.1), class = shape))

fits <- map(set_names(prey), \(p) {
  f <- bf(reformulate(c("didinium", "land_id", "seed", "edge"), p),
          hu ~ didinium + land_id + seed + edge)
  brm(f, data = dat, family = hurdle_negbinomial(), prior = priors,
      chains = 4, cores = n_cores, iter = 2000, warmup = 1000,
      seed = 20261018, refresh = 0, silent = 2)
})

# Diagnostics ---------------------------------------------------------------
diag <- imap_dfr(fits, \(f, p) {
  s <- summarise_draws(as_draws_df(f), rhat, ess_bulk, ess_tail) |>
    filter(!str_starts(variable, "lp__|lprior"))
  np <- nuts_params(f)
  tibble(prey = p, n_par = nrow(s), rhat_max = max(s$rhat),
         ess_bulk_min = min(s$ess_bulk), ess_tail_min = min(s$ess_tail),
         divergent = sum(np$Value[np$Parameter == "divergent__"]))
})
coefs <- imap_dfr(fits, \(f, p) as_tibble(fixef(f), rownames = "term") |> mutate(prey = p, .before = 1))

# Posterior predictive checks: proportion of zeros and mean/sd of log1p.
ppc <- imap_dfr(fits, \(f, p) {
  yrep <- posterior_predict(f, ndraws = 1000)
  y <- dat[[p]]
  stat <- list(prop_zero = \(v) mean(v == 0), mean_log1p = \(v) mean(log1p(v)),
               sd_log1p = \(v) sd(log1p(v)))
  imap_dfr(stat, \(fn, nm) {
    r <- apply(yrep, 1, fn)
    tibble(prey = p, statistic = nm, observed = fn(y), rep_median = median(r),
           rep_lower = quantile(r, 0.025), rep_upper = quantile(r, 0.975),
           p_upper = mean(r >= fn(y)))
  })
})
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
g <- imap(fits, \(f, p) pp_check(f, type = "dens_overlay", ndraws = 50) +
            scale_x_continuous(trans = "log1p") + ggtitle(p))
ggsave(file.path(fig_dir, paste0("cascade_prey_ppc", sfx, phase1_tag(), ".png")), patchwork::wrap_plots(g), width = 8, height = 3.5)

# Path a: Didinium -> prey, on the Hmsc covariate scale --------------------
# For every draw, predictive counts of all patches with Didinium set to 0 and
# to 1; a = mean over patches of the difference in z.
a_draws <- map(set_names(prey), \(p) {
  nd0 <- mutate(dat, didinium = 0); nd1 <- mutate(dat, didinium = 1)
  z <- \(nd) (log1p(posterior_predict(fits[[p]], newdata = nd)) - zpar[[p]][["m"]]) / zpar[[p]][["s"]]
  rowMeans(z(nd1) - z(nd0))
})
a_summary <- imap_dfr(a_draws, \(a, p) tibble(prey = p, a_mean = mean(a),
                                               a_lower = quantile(a, 0.025), a_upper = quantile(a, 0.975),
                                               p_neg = mean(a < 0)))

# Path b and the direct effect from Hmsc --------------------------------------
m <- readRDS(file.path("output/models", paste0(hmsc_stub, ".rds")))
post <- poolMcmcChains(m$postList)
B <- \(v) do.call(rbind, map(post, \(s) s$Beta[which(m$covNames == v), ]))
direct <- B("didinium"); b_par <- B("paramecium"); b_col <- B("colpidium")
n <- min(nrow(direct), length(a_draws$paramecium))
i_h <- sample(nrow(direct), n); i_a <- sample(length(a_draws$paramecium), n)
ind_par <- b_par[i_h, ] * a_draws$paramecium[i_a]
ind_col <- b_col[i_h, ] * a_draws$colpidium[i_a]
indirect <- ind_par + ind_col
total <- direct[i_h, ] + indirect

sumd <- \(x, nm) tibble("{nm}" := colMeans(x), "{nm}_p_pos" := colMeans(x > 0))
by_otu <- bind_cols(tibble(otu = m$spNames, prevalence = colMeans(m$Y)),
                    sumd(direct[i_h, ], "direct"), sumd(indirect, "indirect"),
                    sumd(ind_par, "via_paramecium"), sumd(ind_col, "via_colpidium"),
                    sumd(total, "total"))
supp <- \(p) c(pos = sum(p > 0.95), neg = sum(p < 0.05))
summary_tbl <- tibble(
  effect = c("direct", "indirect", "via_paramecium", "via_colpidium", "total"),
  median_over_otus = map_dbl(effect, \(e) median(by_otu[[e]])),
  n_pos_0.95 = map_int(effect, \(e) supp(by_otu[[paste0(e, "_p_pos")]])[["pos"]]),
  n_neg_0.95 = map_int(effect, \(e) supp(by_otu[[paste0(e, "_p_pos")]])[["neg"]]),
  # Posterior of the mean over OTUs (community-level effect).
  mean_over_otus = map_dbl(list(direct[i_h, ], indirect, ind_par, ind_col, total), \(x) mean(rowMeans(x))),
  mean_lower = map_dbl(list(direct[i_h, ], indirect, ind_par, ind_col, total), \(x) quantile(rowMeans(x), 0.025)),
  mean_upper = map_dbl(list(direct[i_h, ], indirect, ind_par, ind_col, total), \(x) quantile(rowMeans(x), 0.975)),
  prop_of_total = mean_over_otus / mean_over_otus[effect == "total"])

# Check against the total effect of the model without prey (analysis/20).
m1a <- read_csv(sprintf("output/phase1/hmsc/hmsc_cascade_by_otu%s.csv", phase1_tag()), show_col_types = FALSE)
check <- tibble(cor_total_vs_noprey = cor(by_otu$total, m1a$total[match(by_otu$otu, m1a$otu)]),
                median_total = median(by_otu$total),
                median_noprey_total = median(m1a$total))

write_csv(diag, file.path(out_dir, paste0("cascade_prey_diagnostics", sfx, ".csv")))
write_csv(coefs, file.path(out_dir, paste0("cascade_prey_coefs", sfx, ".csv")))
write_csv(ppc, file.path(out_dir, paste0("cascade_prey_ppc", sfx, ".csv")))
write_csv(a_summary, file.path(out_dir, paste0("cascade_path_a", sfx, ".csv")))
write_csv(by_otu, file.path(out_dir, paste0("cascade_paths_by_otu", sfx, ".csv")))
write_csv(summary_tbl, file.path(out_dir, paste0("cascade_paths_summary", sfx, ".csv")))
write_csv(check, file.path(out_dir, paste0("cascade_paths_check", sfx, ".csv")))
print(diag); print(coefs, n = Inf); print(ppc); print(a_summary)
print(summary_tbl, width = Inf); print(check)
