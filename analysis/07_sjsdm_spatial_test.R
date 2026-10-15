# Phase 1: does a reduced spatial block give a valid sjSDM partition? --------
# The pilot (05) produced impossible anova() fractions with 176 MEMs and weak
# regularisation. Here: 15 MEMs per landscape (60 columns), stronger spatial
# penalty, more iterations, presence/absence set only.
# Pass criteria: (1) log-likelihoods ordered Null <= submodels <= Saturated,
# with all binomial log-likelihoods <= 0; (2) Full fits at least as well as
# every nested submodel; (3) McFadden fractions within [0, 1] except small
# negative shared fractions (> -0.02).
# Run from the project root: Rscript analysis/07_sjsdm_spatial_test.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(sjSDM)
})

d <- readRDS("data/derived/phase1_inputs.rds")
env <- d$env
n_mem <- 15L
keep <- unlist(map(c("No_2", "No_3", "High_2", "High_3"),
                   \(L) paste0(L, "_MEM", seq_len(n_mem))))
mem <- as.data.frame(d$mem[, keep])

fit_file <- "output/models/spatial_test_m2_pa.rds"
t0 <- Sys.time()
if (file.exists(fit_file)) {
  m <- readRDS(fit_file)  # reuse a completed fit (e.g. after an interrupted anova)
} else {
  m <- sjSDM(
    Y = d$Y_pa,
    env = linear(env, ~ land_id + seed + didinium + paramecium + colpidium + edge,
                 lambda = 0.01, alpha = 0.5),
    spatial = linear(mem, ~ 0 + ., lambda = 0.1, alpha = 0.5),
    biotic = bioticStruct(lambda = 0.01, alpha = 0.5),
    family = binomial("probit"), iter = 300L, sampling = 1000L,
    device = "cpu", seed = 1L, verbose = FALSE
  )
  saveRDS(m, fit_file)
}
t_fit <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
message(sprintf("Fit: %.1f min", t_fit))

t0 <- Sys.time()
an <- anova(m, samples = 500L, verbose = FALSE)
t_an <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
saveRDS(an, "output/models/spatial_test_anova_pa.rds")

res <- an$results
ll <- setNames(res$ll, res$models)
sub <- c("F_A", "F_B", "F_S", "F_AB", "F_AS", "F_BS")
checks <- c(
  ll_nonpositive = all(ll[c(sub, "Full", "Null", "Saturated")] <= 0),
  null_lowest = all(ll[c(sub, "Full")] >= ll["Null"]),
  saturated_highest = all(ll[c(sub, "Full", "Null")] <= ll["Saturated"]),
  full_beats_submodels = all(ll["Full"] >= ll[sub]),
  mcfadden_in_range = all(res$`R2 McFadden`[res$models %in% c("F_A", "F_B", "F_S", "Full")] |>
                            between(0, 1)) &&
    all(res$`R2 McFadden`[res$models %in% c("F_AB", "F_AS", "F_BS", "F_ABS")] > -0.02)
)
out <- list(fit_min = t_fit, anova_min = t_an, checks = checks,
            table = res[, c("models", "ll", "Deviance", "R2 McFadden")])
saveRDS(out, "output/models/spatial_test_summary.rds")
print(out)
message(if (all(checks)) "PASS" else "FAIL")
