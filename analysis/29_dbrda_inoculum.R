# Mon Oct 19 09:02:24 2026 ------------------------------
# Phase 1: legacy of the bacterial inoculum --------------------------------------
# The ciliates were inoculated together with bacteria from their stock cultures
# (2013 experiment notes), so the prey-bacteria associations may reflect the
# inoculum rather than grazing. Pooled db-RDA as in analysis/22 (landscape as
# condition, permutations within landscapes), adding the inoculated species
# (1 = Paramecium, 2 = Colpidium, 3 = none) as a factor: its marginal effect,
# and the marginal prey effects with and without it. Also the total effect
# of Didinium on composition (model without prey).
# Usage: Rscript analysis/29_dbrda_inoculum.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
})
set.seed(20261019)
source("R/functions.R")
out_dir <- paste0("output/phase1/extras", phase1_tag())
d <- readRDS(phase1_inputs_file())
s <- d$samples
rar <- d$rarefied_counts[s$sample_id, ]
X <- d$env |> mutate(land_id = s$land_id, inoc = factor(s$inoc_sp_code, 1:3, c("paramecium", "colpidium", "none")))

# Association between the inoculated species and week-6 prey presence.
inoc_prey <- s |>
  mutate(inoc = X$inoc) |>
  summarise(n = n(), para_present = mean(paramecium > 0), colp_present = mean(colpidium > 0),
            para_log_mean = mean(log1p(paramecium)), colp_log_mean = mean(log1p(colpidium)), .by = inoc)

fits <- list(
  base = ~ seed + didinium + paramecium + colpidium + edge + Condition(land_id),
  inoc = ~ seed + didinium + paramecium + colpidium + edge + inoc + Condition(land_id),
  inoc_only = ~ inoc + Condition(land_id),
  # Total effect of Didinium on composition (prey left out, so the effect
  # running through the prey is included), for the cascade (plan section 54).
  no_prey = ~ didinium + seed + edge + Condition(land_id)
)
res <- map_dfr(c(hellinger = "hellinger", rclr = "rclr"), \(tr) {
  Y <- decostand(rar, tr)
  imap_dfr(fits, \(f, nm) {
    f <- update(f, Y ~ .)
    environment(f) <- environment()
    fit <- rda(f, data = X)
    a <- anova(fit, by = "margin", permutations = how(blocks = X$land_id, nperm = 999))
    tibble(transform = tr, model = nm, term = rownames(a), df = a$Df, variance = a$Variance,
           F = a$F, p = a$`Pr(>F)`, r2adj_model = RsquareAdj(fit)$adj.r.squared)
  })
}) |> filter(term != "Residual")

write_csv(inoc_prey, file.path(out_dir, "inoculum_prey.csv"))
write_csv(res, file.path(out_dir, "dbrda_pooled_inoculum.csv"))
print(inoc_prey)
print(res, n = Inf)
