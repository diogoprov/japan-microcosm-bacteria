# Thu Oct 22 20:16:15 2026 ------------------------------
# Phase 1b: independent check of the fixed effects with a count JSDM (gllvm) --
# Negative binomial GLLVM (Niku et al. 2019) of the raw read counts of the
# 339 modelled ASVs, with log(sequencing depth) as offset, so that occurrence
# and abundance enter one model instead of the presence/absence plus
# conditional-abundance split used in Hmsc. Same fixed effects as the Hmsc
# occurrence model (landscape, seed, Didinium, Paramecium, Colpidium, edge)
# and two latent variables for residual co-occurrence; no spatial term.
# Variational approximation (EVA), several random starts to detect multiple
# optima (the Hmsc fit had three posterior modes). Output: number of ASVs with
# a positive or negative effect (95% Wald interval excluding zero) per
# predictor, to compare with the Hmsc counts, and the per-ASV coefficients
# correlated with the Hmsc posterior means.
# Usage: PHASE1_DATA=asv Rscript analysis/40_gllvm_nb.R [n_init] [num_lv]
# Output: output/phase1/extras_asv/gllvm_*.csv, output/models/gllvm_nb_asv.rds

suppressPackageStartupMessages({
  library(tidyverse)
  library(gllvm)
  library(Hmsc)
})
source("R/functions.R")
stopifnot(phase1_source() == "asv")
args <- commandArgs(trailingOnly = TRUE)
n_init <- if (length(args) >= 1) as.integer(args[1]) else 10L
num_lv <- if (length(args) >= 2) as.integer(args[2]) else 2L
out_dir <- paste0("output/phase1/extras", phase1_tag())
set.seed(20261022)

d <- readRDS(phase1_inputs_file())
s <- d$samples
counts <- phase1_counts(s$sample_id)
depth <- colSums(counts)
Y <- t(counts[colnames(d$Y_pa), ])
stopifnot(identical(rownames(Y), s$sample_id), all(depth > 0))
X <- d$env |> select(land_id, seed, didinium, paramecium, colpidium, edge)
terms <- c("seed", "didinium", "paramecium", "colpidium", "edge")

t0 <- Sys.time()
fit <- gllvm(y = Y, X = X, formula = ~ land_id + seed + didinium + paramecium + colpidium + edge,
             family = "negative.binomial", num.lv = num_lv, offset = log(depth),
             method = "EVA", n.init = n_init, sd.errors = TRUE, seed = 20261022)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
message(sprintf("gllvm fitted in %.1f min; logLik %.1f", mins, logLik(fit)))
saveRDS(fit, sprintf("output/models/gllvm_nb_lv%d%s.rds", num_lv, phase1_tag()))

# Per-ASV coefficients and Wald intervals.
b <- fit$params$Xcoef
se <- fit$sd$Xcoef
coef_tab <- map_dfr(terms, \(k) tibble(asv = rownames(b), term = k, est = b[, k], se = se[, k])) |>
  mutate(lo = est - 1.96 * se, hi = est + 1.96 * se,
         sign = case_when(lo > 0 ~ "pos", hi < 0 ~ "neg", .default = "none"))
counts_tab <- coef_tab |> count(term, sign) |> pivot_wider(names_from = sign, values_from = n, values_fill = 0)

# Agreement with the Hmsc occurrence model (posterior means, mode 1).
m <- readRDS("output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_asv_mode1.rds")
pm <- getPostEstimate(m, "Beta")$mean
agree <- map_dfr(terms, \(k) {
  h <- setNames(pm[which(m$covNames == k), ], m$spNames)[rownames(b)]
  tibble(term = k, spearman = cor(h, b[, k], method = "spearman"),
         sign_agree = mean(sign(h) == sign(b[, k])))
})

write_csv(coef_tab, file.path(out_dir, "gllvm_coefs.csv"))
write_csv(counts_tab, file.path(out_dir, "gllvm_counts.csv"))
write_csv(agree, file.path(out_dir, "gllvm_vs_hmsc.csv"))
write_csv(tibble(n_init, num_lv, minutes = mins, logLik = as.numeric(logLik(fit)),
                 converged = isTRUE(fit$convergence)),
          file.path(out_dir, "gllvm_fit.csv"))
print(counts_tab)
print(agree)
message("gllvm done")
