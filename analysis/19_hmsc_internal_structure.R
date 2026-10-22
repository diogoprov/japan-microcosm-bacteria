# Phase 1: internal structure and fixed effects of a fitted Hmsc model --------
# Post-processing only, no refitting. Needs the output of analysis/11 for the
# same model.
#  - Fixed effects (Q1, Q2): per OTU, posterior mean and support of each Beta;
#    counts of OTUs with support > 0.95 for a positive or a negative effect.
#  - Sites (Q4): the site-level shares from analysis/11 (fixed, spatial,
#    non-spatial) summarised by landscape, edge, seed and Didinium, and
#    regressed on these within landscapes; patch age only varies in the High
#    landscapes, so it is tested there alone. Sites are spatially dependent
#    and the shares are posterior means, so the regression SEs are optimistic:
#    descriptive only.
#  - OTUs (Q5): the per-OTU partition against prevalence.
# Usage: Rscript analysis/19_hmsc_internal_structure.R <model stub>

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})

stub <- commandArgs(trailingOnly = TRUE)[1]
out_dir <- "output/phase1/hmsc"
m <- readRDS(file.path("output/models", paste0(stub, ".rds")))
source("R/functions.R")
d <- readRDS(phase1_inputs_file())
stopifnot(identical(rownames(m$Y), d$samples$sample_id))

# Fixed effects ---------------------------------------------------------------
be <- getPostEstimate(m, parName = "Beta")
beta <- expand_grid(term = m$covNames, otu = m$spNames) |>
  mutate(mean = as.vector(t(be$mean)), support = as.vector(t(be$support)),
         prevalence = rep(if (anyNA(m$Y)) colMeans(!is.na(m$Y)) else colMeans(m$Y), length(m$covNames)))
beta_summary <- beta |>
  filter(term != "(Intercept)") |>
  group_by(term) |>
  summarise(n_otu = n(), n_pos_0.95 = sum(support > 0.95), n_neg_0.95 = sum(support < 0.05),
            prop_supported = mean(support > 0.95 | support < 0.05),
            mean_beta_median = median(mean), mean_beta_q05 = quantile(mean, 0.05),
            mean_beta_q95 = quantile(mean, 0.95), .groups = "drop")

# Sites -----------------------------------------------------------------------
sites <- read_csv(file.path(out_dir, paste0(stub, "_vp_split_sites.csv")), show_col_types = FALSE) |>
  left_join(transmute(d$samples, sample_id, land_id, disturbance, patch_age,
                      seed, didinium = d$env$didinium == 1, edge = d$env$edge == 1),
            by = "sample_id")
stopifnot(!anyNA(sites$land_id))
shares <- c("fixed", "spatial", "nonspatial")
site_by <- map_dfr(c("land_id", "edge", "seed", "didinium"), \(g)
  sites |>
    group_by(level = as.character(.data[[g]])) |>
    summarise(n = n(), across(all_of(shares), mean), .groups = "drop") |>
    mutate(grouping = g, .before = 1))
fit_share <- function(y, data, f) {
  fit <- lm(reformulate(f, y), data = data)
  ci <- confint(fit)
  tibble(share = y, term = names(coef(fit)), estimate = coef(fit),
         lower = ci[, 1], upper = ci[, 2], r2 = summary(fit)$r.squared)
}
site_lm <- bind_rows(
  map_dfr(shares, \(y) fit_share(y, sites, c("land_id", "seed", "didinium", "edge"))) |>
    mutate(model = "all landscapes"),
  map_dfr(shares, \(y) fit_share(y, filter(sites, disturbance == "High") |> droplevels(),
                                 c("land_id", "seed", "didinium", "edge", "patch_age"))) |>
    mutate(model = "High only (+ patch age)")) |>
  filter(term != "(Intercept)", !str_starts(term, "land_id"))

# OTUs ------------------------------------------------------------------------
species <- read_csv(file.path(out_dir, paste0(stub, "_vp_split_species.csv")), show_col_types = FALSE)
comp <- setdiff(names(species), c("otu", "prevalence"))
species_prev <- species |>
  mutate(prev_class = cut(prevalence, c(0.1, 0.2, 0.4, 0.6, 1), include.lowest = TRUE)) |>
  group_by(prev_class) |>
  summarise(n = n(), across(all_of(comp), mean), .groups = "drop")
species_cor <- tibble(component = comp,
                      spearman_with_prevalence = map_dbl(comp, \(k)
                        cor(species[[k]], species$prevalence, method = "spearman")))

write_csv(beta, file.path(out_dir, paste0(stub, "_beta_by_otu.csv")))
write_csv(beta_summary, file.path(out_dir, paste0(stub, "_beta_summary.csv")))
write_csv(site_by, file.path(out_dir, paste0(stub, "_sites_by_group.csv")))
write_csv(site_lm, file.path(out_dir, paste0(stub, "_sites_lm.csv")))
write_csv(species_prev, file.path(out_dir, paste0(stub, "_species_by_prevalence.csv")))
write_csv(species_cor, file.path(out_dir, paste0(stub, "_species_prevalence_cor.csv")))
print(beta_summary, width = Inf)
print(site_by, n = Inf, width = Inf)
print(site_lm, n = Inf, width = Inf)
print(species_prev, width = Inf)
print(species_cor)
