# Phase 1: summary of the Hmsc model variants (analysis/24) -------------------
# For each variant: convergence (from analysis/10), mean variance fractions,
# and agreement of the shared fixed effects with the main model (correlation
# of posterior means over the common OTUs and number of OTUs with support
# > 0.95). Variant-specific outputs:
#   m4_high      OTUs with a supported patch-age effect.
#   m3_protists  residual associations between each protist and the
#                bacterial OTUs, per random level and in total (support of
#                the residual correlation > 0.95 positive or negative).
# The chains of every variant stuck in different modes of the discrete
# spatial scale (alpha 0.5, 1.0 or ~1.4; the main model had all four chains
# at ~1.4), so the pooled diagnostics fail. A per-chain table gives the
# chain's alpha and the correlation of its posterior-mean Betas with the
# main model, to see whether the fixed effects depend on the alpha mode.
# Usage: Rscript analysis/25_hmsc_variants_compare.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
hm <- "output/phase1/hmsc"
out_dir <- "output/phase1/extras"
prefix <- "hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12"
variants <- c("m4_high", "m3_protists", "s_didcount", "s_nopilot", "s_rowbatch")
main <- readRDS(file.path("output/models", paste0(prefix, ".rds")))
bm <- getPostEstimate(main, "Beta")

conv <- map_dfr(variants, \(v) {
  f <- file.path(hm, sprintf("%s_%s_convergence.csv", prefix, v))
  if (!file.exists(f)) return(NULL)
  read_csv(f, show_col_types = FALSE) |> mutate(variant = v, .before = 1)
}) |>
  mutate(flag = if_else(prop_rhat_gt_1.1 > 0.05 | ess_q05 < 100, "fail", "ok"))

vp <- map_dfr(variants, \(v) {
  f <- file.path(hm, sprintf("%s_%s_vp.csv", prefix, v))
  if (!file.exists(f)) return(NULL)
  read_csv(f, show_col_types = FALSE) |> mutate(variant = v, .before = 1)
})

models <- map(set_names(variants), \(v) {
  f <- file.path("output/models", sprintf("%s_%s.rds", prefix, v))
  if (file.exists(f)) readRDS(f) else NULL
}) |> compact()

beta_agree <- imap_dfr(models, \(m, v) {
  b <- getPostEstimate(m, "Beta")
  otus <- intersect(m$spNames, main$spNames)
  terms <- setdiff(intersect(m$covNames, main$covNames), "(Intercept)")
  map_dfr(terms, \(k) {
    x <- b$mean[k == m$covNames, otus]; y <- bm$mean[k == main$covNames, otus]
    sv <- b$support[k == m$covNames, otus]; sm <- bm$support[k == main$covNames, otus]
    tibble(variant = v, term = k, n_otu = length(otus), cor_with_main = cor(x, y),
           n_supported_variant = sum(sv > 0.95 | sv < 0.05),
           n_supported_main = sum(sm > 0.95 | sm < 0.05))
  })
})

chain_alpha <- \(m) map_dbl(m$postList, \(ch) mean(map_dbl(ch, \(p) m$rL[[1]]$alphapw[p$Alpha[[1]][1], 1])))
beta_chain <- imap_dfr(c(list(main = main), models), \(m, v) {
  otus <- intersect(m$spNames, main$spNames)
  terms <- setdiff(intersect(m$covNames, main$covNames), "(Intercept)")
  al <- chain_alpha(m)
  map_dfr(seq_along(m$postList), \(ch) {
    b <- Reduce(`+`, map(m$postList[[ch]], \(p) p$Beta)) / length(m$postList[[ch]])
    dimnames(b) <- list(m$covNames, m$spNames)
    map_dfr(terms, \(k) tibble(variant = v, chain = ch, alpha_mean = al[ch], term = k,
                               cor_with_main = cor(b[k, otus], bm$mean[k == main$covNames, otus])))
  })
})

extra <- list()
if (!is.null(models$m4_high)) {
  m <- models$m4_high
  b <- getPostEstimate(m, "Beta")
  k <- which(m$covNames == "patch_age")
  extra$patch_age <- tibble(n_otu = m$ns, n_pos_0.95 = sum(b$support[k, ] > 0.95),
                            n_neg_0.95 = sum(b$support[k, ] < 0.05),
                            median_mean = median(b$mean[k, ]))
}
if (!is.null(models$m3_protists)) {
  m <- models$m3_protists
  prot <- grep("^prot_", m$spNames, value = TRUE)
  bact <- setdiff(m$spNames, prot)
  # Total residual correlation: Omega summed over levels, per posterior draw.
  post <- poolMcmcChains(m$postList)
  tot <- map(post, \(p) {
    om <- Reduce(`+`, map(p$Lambda, crossprod))
    dimnames(om) <- list(m$spNames, m$spNames)
    cov2cor(om)[prot, bact]
  })
  arr <- simplify2array(tot)
  sup <- apply(arr > 0, c(1, 2), mean)
  extra$protist_assoc <- tibble(protist = prot,
                                n_bact = length(bact),
                                n_pos_0.95 = rowSums(sup > 0.95), n_neg_0.95 = rowSums(sup < 0.05),
                                median_abs_cor = apply(abs(apply(arr, c(1, 2), mean)), 1, median))
  per_level <- imap_dfr(computeAssociations(m), \(a, l) {
    s <- a$support[prot, bact]
    tibble(level = m$rLNames[l], protist = prot,
           n_pos_0.95 = rowSums(s > 0.95), n_neg_0.95 = rowSums(s < 0.05))
  })
  extra$protist_assoc_level <- per_level
  # Do bacteria associated with Didinium overlap with those that lose their
  # Didinium effect when prey enter the model (analysis/20)?
  casc <- read_csv(file.path(hm, "hmsc_cascade_by_otu.csv"), show_col_types = FALSE)
  extra$protist_vs_cascade <- tibble(otu = bact, cor_didinium = apply(arr["prot_didinium", , ], 1, mean),
                                     cor_paramecium = apply(arr["prot_paramecium", , ], 1, mean),
                                     cor_colpidium = apply(arr["prot_colpidium", , ], 1, mean)) |>
    inner_join(casc, by = "otu") |>
    summarise(cor_assoc_did_vs_total_effect = cor(cor_didinium, total),
              cor_assoc_para_vs_absorbed = cor(cor_paramecium, absorbed),
              cor_assoc_colp_vs_absorbed = cor(cor_colpidium, absorbed))
}

write_csv(conv, file.path(out_dir, "variants_convergence.csv"))
write_csv(vp, file.path(out_dir, "variants_vp.csv"))
write_csv(beta_agree, file.path(out_dir, "variants_beta_agreement.csv"))
write_csv(beta_chain, file.path(out_dir, "variants_beta_by_chain.csv"))
iwalk(extra, \(x, nm) write_csv(x, file.path(out_dir, sprintf("variants_%s.csv", nm))))
print(select(conv, variant, parameter, rhat_max, prop_rhat_gt_1.1, ess_q05, flag), n = Inf)
print(pivot_wider(vp, names_from = variant, values_from = mean_fraction), n = Inf)
print(beta_agree, n = Inf)
print(beta_chain |> pivot_wider(names_from = term, values_from = cor_with_main), n = Inf, width = Inf)
walk(extra, \(x) print(x, n = Inf, width = Inf))
