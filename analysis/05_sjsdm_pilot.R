# Phase 1 pilot: timing and first convergence check for sjSDM --------------
# Short fits of model M2 (full environment + space + biotic) with fixed
# regularisation, for both response sets. Not used for inference.
# Run from the project root: Rscript analysis/05_sjsdm_pilot.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(sjSDM)
})

d <- readRDS("data/derived/phase1_inputs.rds")
env <- d$env
mem <- d$mem
iter_pilot <- 200L
lam <- 0.01
alp <- 0.5

f_env <- ~ land_id + seed + didinium + paramecium + colpidium + edge

fit_m2 <- function(Y, family, iter) {
  t0 <- Sys.time()
  m <- sjSDM(
    Y = Y,
    env = linear(env, f_env, lambda = lam, alpha = alp),
    spatial = linear(as.data.frame(mem), ~ 0 + ., lambda = lam, alpha = alp),
    biotic = bioticStruct(lambda = lam, alpha = alp),
    family = family, iter = iter, sampling = 1000L, se = FALSE,
    device = "cpu", seed = 1L, verbose = FALSE
  )
  list(model = m, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

log_step <- function(step, secs, iterations = NA) {
  row <- tibble(step = step, iterations = iterations, seconds = round(secs, 1),
                sec_per_iter = round(secs / iterations, 1), finished = format(Sys.time()))
  f <- "output/models/pilot_timing.csv"
  write_csv(row, f, append = file.exists(f))
  print(row)
}
unlink("output/models/pilot_timing.csv")

res <- list()
res$pa <- fit_m2(d$Y_pa, binomial("probit"), iter_pilot)
saveRDS(res$pa, "output/models/pilot_m2_pa.rds")
log_step("M2 presence/absence (466 OTUs)", res$pa$secs, iter_pilot)

res$ab <- fit_m2(d$Y_ab, "nbinom", iter_pilot)
saveRDS(res$ab, "output/models/pilot_m2_ab.rds")
log_step("M2 abundance nbinom (150 OTUs)", res$ab$secs, iter_pilot)

hist_df <- imap_dfr(res, \(r, nm) tibble(set = nm, iter = seq_along(as.numeric(r$model$history)),
                                          loss = as.numeric(r$model$history)))
write_csv(hist_df, "output/models/pilot_loss_history.csv")

# Time a reduced anova (variance partitioning) on the PA pilot fit.
t0 <- Sys.time()
an_pa <- anova(res$pa$model, samples = 500L, verbose = FALSE)
saveRDS(an_pa, "output/models/pilot_anova_pa.rds")
log_step("anova, 500 samples (PA)", as.numeric(difftime(Sys.time(), t0, units = "secs")))
print(an_pa)
