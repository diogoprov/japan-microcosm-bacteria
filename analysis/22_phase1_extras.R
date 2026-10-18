# Phase 1: items of the original plan not yet covered (post-processing) -------
# No Hmsc refitting. For the main model (fine two-level Hmsc):
#  1. Posterior predictive check: OTU prevalence and patch richness simulated
#     from the posterior against the observed values, in-sample and from the
#     held-out predictions of the spatial CV (analysis/12).
#  2. Patch descriptors for the site-level analysis: LCBD (Hellinger, within
#     each landscape), richness, environmental and spatial distinctiveness
#     (distance of the patch from its landscape centroid in standardised
#     environment and in coordinates), joined to the site-level shares.
#  3. Per-OTU partition against mean relative abundance and phylum.
#  4. Fixed effects with and without the spatial component (main model vs.
#     the one-level model without space, S0): spatial confounding check.
# Composition-based (rarefied counts, 2000 reads):
#  5. Pooled db-RDA with landscape as condition and permutations restricted
#     within landscapes.
#  6. Moran spectral randomisation (adespatial::msr) of the environmental
#     fraction per landscape, to correct for spatial autocorrelation in both
#     environment and composition (Clappe et al. 2018).
#  7. Bacteria vs. protists: the same resource / space partition per
#     landscape for both communities (descriptive comparison with the protist
#     analysis of Livingston et al. 2017).
# Usage: Rscript analysis/22_phase1_extras.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
  library(vegan)
  library(adespatial)
  library(spdep)
})
set.seed(20261018)
out_dir <- "output/phase1/extras"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
main <- "hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12"
m <- readRDS(file.path("output/models", paste0(main, ".rds")))
d <- readRDS("data/derived/phase1_inputs.rds")
s <- d$samples
stopifnot(identical(rownames(m$Y), s$sample_id))
lands <- levels(s$land_id)

# 1. Posterior predictive check ------------------------------------------------
pp <- computePredictedValues(m, expected = FALSE, thin = 5)  # site x OTU x 200 draws
prev_sim <- apply(pp, c(2, 3), mean)
rich_sim <- apply(pp, c(1, 3), sum)
ppc_otu <- tibble(otu = colnames(m$Y), observed = colMeans(m$Y),
                  lower = apply(prev_sim, 1, quantile, 0.025), upper = apply(prev_sim, 1, quantile, 0.975),
                  p_pred = rowMeans(prev_sim >= observed))
ppc_site <- tibble(sample_id = s$sample_id, land_id = s$land_id, observed = rowSums(m$Y),
                   mean_sim = rowMeans(rich_sim),
                   lower = apply(rich_sim, 1, quantile, 0.025), upper = apply(rich_sim, 1, quantile, 0.975))
ppc_summary <- tibble(
  check = c("OTU prevalence inside 95% PI", "patch richness inside 95% PI",
            "correlation observed vs. mean simulated richness"),
  value = c(mean(ppc_otu$observed >= ppc_otu$lower & ppc_otu$observed <= ppc_otu$upper),
            mean(ppc_site$observed >= ppc_site$lower & ppc_site$observed <= ppc_site$upper),
            cor(ppc_site$observed, ppc_site$mean_sim)))
rm(pp)
# The in-sample check conditions on each patch's latent factors and is weak;
# the same check on the held-out predictions of the spatial CV is stricter.
cv <- readRDS(file.path("output/models", paste0(main, "_cv4.rds")))$pred
draws <- seq(1, dim(cv)[3], by = 5)
rich_cv <- sapply(draws, \(k) rowSums(matrix(rbinom(length(cv[, , k]), 1, cv[, , k]), nrow(cv))))
prev_cv <- sapply(draws, \(k) colMeans(matrix(rbinom(length(cv[, , k]), 1, cv[, , k]), nrow(cv))))
ppc_site$cv_mean <- rowMeans(rich_cv)
ppc_site$cv_lower <- apply(rich_cv, 1, quantile, 0.025)
ppc_site$cv_upper <- apply(rich_cv, 1, quantile, 0.975)
ppc_otu$cv_lower <- apply(prev_cv, 1, quantile, 0.025)
ppc_otu$cv_upper <- apply(prev_cv, 1, quantile, 0.975)
ppc_summary <- bind_rows(ppc_summary, tibble(
  check = c("CV: OTU prevalence inside 95% PI", "CV: patch richness inside 95% PI",
            "CV: correlation observed vs. mean simulated richness"),
  value = c(mean(ppc_otu$observed >= ppc_otu$cv_lower & ppc_otu$observed <= ppc_otu$cv_upper),
            mean(ppc_site$observed >= ppc_site$cv_lower & ppc_site$observed <= ppc_site$cv_upper),
            cor(ppc_site$observed, ppc_site$cv_mean))))
rm(cv)

# 2. Patch descriptors ---------------------------------------------------------
rar <- d$rarefied_counts[s$sample_id, ]
stopifnot(identical(rownames(rar), s$sample_id))
hel <- decostand(rar, "hellinger")
envz <- d$env |> transmute(seed, didinium, paramecium, colpidium, patch_age)
desc <- map_dfr(lands, \(L) {
  i <- which(s$land_id == L)
  bd <- beta.div(hel[i, ], method = "euclidean", nperm = 0)
  e <- scale(envz[i, apply(envz[i, ], 2, sd) > 0, drop = FALSE])
  xy <- cbind(s$x[i], s$y[i])
  tibble(sample_id = s$sample_id[i], LCBD = bd$LCBD, BDtotal = bd$beta["BDtotal"],
         richness = rowSums(rar[i, ] > 0),
         env_distinct = sqrt(rowSums(e^2)),
         space_distinct = sqrt(rowSums(sweep(xy, 2, colMeans(xy))^2)))
})
sites <- read_csv(file.path("output/phase1/hmsc", paste0(main, "_vp_split_sites.csv")),
                  show_col_types = FALSE) |>
  left_join(desc, by = "sample_id") |>
  left_join(transmute(s, sample_id, land_id, disturbance, x, y, patch_age,
                      seed = d$env$seed, didinium = d$env$didinium, edge = d$env$edge),
            by = "sample_id")
site_cor <- expand_grid(share = c("fixed", "spatial", "nonspatial"),
                        descriptor = c("LCBD", "richness", "env_distinct", "space_distinct")) |>
  mutate(spearman_within = map2_dbl(share, descriptor, \(a, b) {
    # mean of within-landscape correlations
    mean(map_dbl(lands, \(L) { z <- filter(sites, land_id == L); cor(z[[a]], z[[b]], method = "spearman") }))
  }))

# 3. OTU partition vs. abundance and phylum -------------------------------------
tax <- read_csv("data/derived/taxonomy.csv", show_col_types = FALSE)
counts <- readRDS("data/derived/otu_counts_prokaryote.rds")[, s$sample_id]
rel <- rowMeans(sweep(counts, 2, colSums(counts), "/"))
sp <- read_csv(file.path("output/phase1/hmsc", paste0(main, "_vp_split_species.csv")),
               show_col_types = FALSE) |>
  mutate(fixed = landscape + seed + didinium + prey + edge, rel_abund = rel[otu]) |>
  left_join(select(tax, otu, phylum = rdp_phylum), by = "otu")
otu_abund_cor <- tibble(component = c("fixed", "spatial", "nonspatial"),
                        spearman_rel_abund = map_dbl(component, \(k) cor(sp[[k]], sp$rel_abund, method = "spearman")))
otu_phylum <- sp |>
  mutate(phylum = fct_lump_min(replace_na(phylum, "unclassified"), 10)) |>
  group_by(phylum) |>
  summarise(n = n(), across(c(fixed, spatial, nonspatial), mean), .groups = "drop") |>
  arrange(desc(n))

# 4. Fixed effects with and without space -----------------------------------------
m0 <- readRDS("output/models/hmsc_m2_pa_alpha_S0.rds")
b1 <- getPostEstimate(m, "Beta"); b0 <- getPostEstimate(m0, "Beta")
stopifnot(identical(m$covNames, m0$covNames))
beta_space <- map_dfr(setdiff(m$covNames, "(Intercept)"), \(k) {
  j <- which(m$covNames == k)
  tibble(term = k, cor_mean = cor(b1$mean[j, ], b0$mean[j, ]),
         slope_space_on_nospace = unname(coef(lm(b1$mean[j, ] ~ b0$mean[j, ]))[2]),
         n_supported_space = sum(b1$support[j, ] > 0.95 | b1$support[j, ] < 0.05),
         n_supported_nospace = sum(b0$support[j, ] > 0.95 | b0$support[j, ] < 0.05))
})

# 5. Pooled db-RDA ------------------------------------------------------------------
X <- d$env |> mutate(land_id = s$land_id)
rclr <- decostand(rar, "rclr")
pooled <- map_dfr(c(hellinger = "hellinger", rclr = "rclr"), \(tr) {
  Y <- if (tr == "hellinger") hel else rclr
  fit <- rda(Y ~ seed + didinium + paramecium + colpidium + edge + Condition(land_id), data = X)
  a <- anova(fit, by = "margin", permutations = how(blocks = X$land_id, nperm = 999))
  tibble(transform = tr, term = rownames(a), df = a$Df, variance = a$Variance, F = a$F,
         p = a$`Pr(>F)`, r2adj_model = RsquareAdj(fit)$adj.r.squared)
}) |> filter(term != "Residual")

# 6. MSR-corrected environmental fraction per landscape ----------------------------
# Rook neighbours among the sampled patches of one landscape.
rook <- \(i) dnearneigh(cbind(s$x[i], s$y[i]), 0, 1.01)
msr_tab <- map_dfr(lands, \(L) {
  i <- which(s$land_id == L)
  lw <- nb2listw(rook(i), style = "B", zero.policy = TRUE)
  mem <- as.data.frame(mem(lw, MEM.autocor = "positive"))
  E <- d$env[i, c("seed", "didinium", "paramecium", "colpidium", if (str_starts(L, "High")) "patch_age")]
  # ade4 varipart: a = environment only, b = shared, c = space only, d = residual.
  vp <- ade4::varipart(as.data.frame(hel[i, ]), E, mem, nrepet = 199, type = "parametric")
  ms <- msr(vp, lw, nrepet = 199)
  tibble(land_id = L, n_mem = ncol(mem),
         env_unique = vp$R2.adj[["a"]], env_total = vp$R2.adj[["a"]] + vp$R2.adj[["b"]],
         env_unique_msr = ms$R2.adj.msr[["a"]],
         env_total_msr = ms$R2.adj.msr[["a"]] + ms$R2.adj.msr[["b"]],
         p_msr = ms$test$pvalue[1])
})

# 7. Bacteria vs. protists ------------------------------------------------------------
prot <- tibble(paramecium = s$paramecium, colpidium = s$colpidium,
               didinium = s$didi_w6)
comm_vp <- map_dfr(lands, \(L) {
  i <- which(s$land_id == L)
  lw <- nb2listw(rook(i), style = "B", zero.policy = TRUE)
  mem <- as.matrix(mem(lw, MEM.autocor = "positive"))
  R <- d$env[i, c("seed", if (str_starts(L, "High")) "patch_age"), drop = FALSE]
  P <- decostand(prot[i, ], "hellinger")
  keep <- rowSums(prot[i, ]) > 0
  bind_rows(
    tibble(community = "bacteria", fraction = c("resource", "space", "shared", "residual"),
           r2adj = varpart(hel[i, ], R, mem)$part$indfract$Adj.R.square),
    tibble(community = "protists", fraction = c("resource", "space", "shared", "residual"),
           r2adj = varpart(P[keep, ], R[keep, , drop = FALSE], mem[keep, ])$part$indfract$Adj.R.square)) |>
    mutate(land_id = L, n_mem = ncol(mem), .before = 1)
})

write_csv(ppc_otu, file.path(out_dir, "ppc_otu.csv"))
write_csv(ppc_site, file.path(out_dir, "ppc_site.csv"))
write_csv(ppc_summary, file.path(out_dir, "ppc_summary.csv"))
write_csv(sites, file.path(out_dir, "sites_with_descriptors.csv"))
write_csv(site_cor, file.path(out_dir, "sites_descriptor_cor.csv"))
write_csv(otu_abund_cor, file.path(out_dir, "otu_abundance_cor.csv"))
write_csv(otu_phylum, file.path(out_dir, "otu_by_phylum.csv"))
write_csv(beta_space, file.path(out_dir, "beta_with_without_space.csv"))
write_csv(pooled, file.path(out_dir, "dbrda_pooled.csv"))
write_csv(msr_tab, file.path(out_dir, "msr_env_fraction.csv"))
write_csv(comm_vp, file.path(out_dir, "bacteria_vs_protists_vp.csv"))
for (x in list(ppc_summary, site_cor, otu_abund_cor, otu_phylum, beta_space, pooled, msr_tab, comm_vp))
  print(x, n = Inf, width = Inf)
