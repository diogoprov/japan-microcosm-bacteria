# Phase 1: cascade test (Q1) — Didinium effect with and without prey ---------
# Compares the Didinium coefficient per OTU between the model without prey
# (M1a, total effect) and the model with prey (M1b, direct effect). Both are
# two-level Hmsc fits with the fine alpha grid. If Didinium acts on bacteria
# through its prey, its effect should shrink when the prey enter the model.
# For each model: OTUs with support > 0.95 (either sign), and the posterior
# of the mean |Beta| over OTUs. Per OTU: total minus direct effect (the part
# that the prey absorb), with its posterior support.
# Usage: Rscript analysis/20_hmsc_cascade.R <M1a stub> <M1b stub>

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})

stubs <- set_names(commandArgs(trailingOnly = TRUE)[1:2], c("total", "direct"))
source("R/functions.R")
out_dir <- "output/phase1/hmsc"
sfx <- phase1_tag()
ms <- map(stubs, \(s) readRDS(file.path("output/models", paste0(s, ".rds"))))
stopifnot(identical(ms$total$spNames, ms$direct$spNames))

# Didinium coefficients: draw x OTU.
did <- map(ms, \(m) {
  k <- which(m$covNames == "didinium")
  do.call(rbind, map(poolMcmcChains(m$postList), \(p) p$Beta[k, ]))
})
stopifnot(ncol(did$total) == ncol(did$direct))  # draw counts may differ

per_model <- imap_dfr(did, \(b, nm) {
  sup <- colMeans(b > 0)
  abs_mean <- rowMeans(abs(b))
  tibble(effect = nm, model = stubs[[nm]], n_otu = ncol(b),
         n_pos_0.95 = sum(sup > 0.95), n_neg_0.95 = sum(sup < 0.05),
         beta_median = median(colMeans(b)),
         mean_abs_beta = mean(abs_mean), mean_abs_beta_lower = quantile(abs_mean, 0.025),
         mean_abs_beta_upper = quantile(abs_mean, 0.975))
})

# Draws of the two models are independent, so the per-OTU difference uses
# the posterior means and sds (normal approximation) rather than paired draws.
by_otu <- tibble(otu = ms$total$spNames, prevalence = colMeans(ms$total$Y),
                 total = colMeans(did$total), direct = colMeans(did$direct),
                 sd_total = apply(did$total, 2, sd), sd_direct = apply(did$direct, 2, sd)) |>
  mutate(absorbed = total - direct,
         z_absorbed = absorbed / sqrt(sd_total^2 + sd_direct^2))
otu_summary <- by_otu |>
  summarise(n_otu = n(), cor_total_direct = cor(total, direct),
            absorbed_median = median(absorbed),
            prop_shrunk = mean(abs(direct) < abs(total)),
            n_absorbed_z_gt_2 = sum(abs(z_absorbed) > 2),
            # OTUs with a supported total effect, and how many keep it.
            n_total_supported = sum(abs(total / sd_total) > 1.96),
            n_direct_supported_among_them = sum(abs(total / sd_total) > 1.96 & abs(direct / sd_direct) > 1.96))

write_csv(per_model, file.path(out_dir, paste0("hmsc_cascade_by_model", sfx, ".csv")))
write_csv(by_otu, file.path(out_dir, paste0("hmsc_cascade_by_otu", sfx, ".csv")))
write_csv(otu_summary, file.path(out_dir, paste0("hmsc_cascade_summary", sfx, ".csv")))
print(per_model, width = Inf)
print(otu_summary, width = Inf)
