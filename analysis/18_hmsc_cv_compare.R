# Phase 1: out-of-sample comparison of Hmsc models from the spatial CV ---------
# Uses the per-draw held-out predictions saved by analysis/12 (probabilities,
# site x OTU x draw). For each held-out site the log predictive density is
#   elpd_i = log mean_s prod_j p_ijs^y_ij (1 - p_ijs)^(1 - y_ij),
# i.e. exact K-fold elpd (the approximate LOO failed, sections 30-31).
# Models are compared with paired differences: per site for elpd (SE =
# sqrt(n) sd of the differences) and per OTU for AUC and Tjur R2.
# A first argument "--tag=<name>" writes hmsc_cv4_compare_<name>*.csv instead
# of overwriting the default output.
# "--cv=cvr4" reads the random-fold CV of analysis/12 instead of the
# quadrant CV ("cv4", default); it must come after --tag if both are given.
# Usage: Rscript analysis/18_hmsc_cv_compare.R [--tag=<name>] [--cv=<cv4|cvr4>] <reference stub> <stub> [<stub> ...]

suppressPackageStartupMessages(library(tidyverse))
source("R/functions.R")

stubs <- commandArgs(trailingOnly = TRUE)
tag <- if (str_starts(stubs[1], "--tag=")) paste0("_", sub("--tag=", "", stubs[1])) else ""
if (nzchar(tag)) stubs <- stubs[-1]
cvt <- if (str_starts(stubs[1], "--cv=")) sub("--cv=", "", stubs[1]) else "cv4"
if (str_starts(stubs[1], "--cv=")) stubs <- stubs[-1]
stopifnot(length(stubs) > 1)
out_dir <- "output/phase1/hmsc"
d <- readRDS(phase1_inputs_file())

log_mean_exp <- \(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }

site_elpd <- function(stub) {
  cv <- readRDS(file.path("output/models", paste0(stub, "_", cvt, ".rds")))
  Y <- readRDS(file.path("output/models", paste0(stub, ".rds")))$Y
  P <- pmin(pmax(cv$pred, 1e-12), 1 - 1e-12)
  stopifnot(identical(dim(P)[1:2], dim(Y)))
  map_dbl(seq_len(nrow(Y)), \(i) {
    y <- Y[i, ]
    o <- !is.na(y)
    ll <- colSums(log(P[i, o, ]) * y[o] + log1p(-P[i, o, ]) * (1 - y[o]))
    log_mean_exp(ll)
  })
}

elpd <- map(set_names(stubs), site_elpd)
fit <- map(set_names(stubs), \(s)
  read_csv(file.path(out_dir, paste0(s, "_", cvt, "_by_otu.csv")), show_col_types = FALSE))

ref <- stubs[1]
cmp <- map_dfr(stubs, \(s) {
  de <- elpd[[s]] - elpd[[ref]]
  da <- fit[[s]]$AUC_cv - fit[[ref]]$AUC_cv
  dt <- fit[[s]]$Tjur_cv - fit[[ref]]$Tjur_cv
  tibble(model = s, elpd_cv = sum(elpd[[s]]),
         elpd_diff_vs_ref = sum(de), se_diff = sqrt(length(de)) * sd(de),
         AUC_cv_median = median(fit[[s]]$AUC_cv), Tjur_cv_median = median(fit[[s]]$Tjur_cv),
         AUC_diff_median = median(da), AUC_prop_better = mean(da > 0),
         Tjur_diff_median = median(dt), Tjur_prop_better = mean(dt > 0))
}) |> mutate(reference = ref)

# Site-level differences by landscape, to see where any gain comes from.
by_land <- map_dfr(stubs[-1], \(s)
  tibble(model = s, land_id = d$samples$land_id, diff = elpd[[s]] - elpd[[ref]])) |>
  group_by(model, land_id) |>
  summarise(n = n(), elpd_diff = sum(diff), se = sqrt(n) * sd(diff), .groups = "drop")

write_csv(cmp, file.path(out_dir, sprintf("hmsc_%s_compare%s.csv", cvt, tag)))
write_csv(by_land, file.path(out_dir, sprintf("hmsc_%s_compare%s_by_landscape.csv", cvt, tag)))
print(cmp, width = Inf)
print(by_land)
