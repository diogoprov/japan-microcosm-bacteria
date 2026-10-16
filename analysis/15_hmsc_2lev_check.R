# Phase 1: automatic check of the two-level Hmsc run ---------------------------
# Reads the run log and the output of analysis/10 for the two-level model and
# writes a short Markdown report: run status, convergence per parameter group
# and random level, number of latent factors, posterior of the spatial scale
# alpha per factor, explanatory fit, WAIC against the one-level models, and
# variance partitioning. Flags convergence problems; no ecological
# interpretation here.
# Usage: Rscript analysis/15_hmsc_2lev_check.R [model stub] [log file]

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})

args <- commandArgs(trailingOnly = TRUE)
stub <- if (length(args) >= 1) args[1] else "hmsc_m2_pa_2lev_s250_t100_tr2500_c4"
log_file <- if (length(args) >= 2) args[2] else "output/models/hmsc_2lev.log"
hm_dir <- "output/phase1/hmsc"
model_file <- file.path("output/models", paste0(stub, ".rds"))
report_file <- file.path(hm_dir, paste0(stub, "_check.md"))

kable <- \(x, digits = 3) paste(knitr::kable(x, format = "pipe", digits = digits), collapse = "\n")
out <- c(sprintf("# Check of `%s`", stub), "", sprintf("Generated %s.", format(Sys.time())), "")

# Run status from the log.
log <- if (file.exists(log_file)) readLines(log_file, warn = FALSE) else character()
errors <- grep("^(Error|Erro)|Execution halted|Execução interrompida", log, value = TRUE)
done <- grep("^Done:", log, value = TRUE)
status <- grep("^exit status", log, value = TRUE)
out <- c(out, "## Run status", "",
         sprintf("- Log: `%s` (%d lines)", log_file, length(log)),
         sprintf("- Start: %s", paste(sub("^start: ", "", grep("^start:", log, value = TRUE)), collapse = "; ")),
         sprintf("- Model: %s", if (length(done)) done else "**no `Done:` line: the fit did not finish**"),
         sprintf("- Exit: %s", if (length(status)) status else "no exit line"),
         if (length(errors)) c("- **Errors in log:**", paste0("    - `", errors, "`")) else "- No errors in log",
         "")

conv_file <- file.path(hm_dir, paste0(stub, "_convergence.csv"))
if (!file.exists(model_file) || !file.exists(conv_file)) {
  out <- c(out, "**Model or diagnostics missing; stopping here.**",
           sprintf("- model file exists: %s", file.exists(model_file)),
           sprintf("- diagnostics file exists: %s", file.exists(conv_file)),
           "", "Last 20 log lines:", "", "```", tail(log, 20), "```")
  writeLines(out, report_file)
  message("Report written (incomplete run): ", report_file)
  quit(status = 0)
}

# Convergence: flag a group when more than 5% of R-hat exceed 1.1 or the
# 5% quantile of ESS is below 100 (of 1000 posterior samples).
conv <- read_csv(conv_file, show_col_types = FALSE) |>
  mutate(flag = case_when(
    n_nan == n ~ "all NaN (constant)",
    prop_rhat_gt_1.1 > 0.05 | ess_q05 < 100 ~ "PROBLEM",
    TRUE ~ "ok"))
conv_ok <- all(conv$flag[!str_starts(conv$parameter, "Alpha")] == "ok")
out <- c(out, "## Convergence", "",
         "Rule: a group is flagged when > 5% of R-hat > 1.1 or ESS 5% quantile < 100 (1000 posterior samples).",
         "", kable(select(conv, -rhat_median)), "",
         sprintf("**Beta and Omega: %s.**", if (conv_ok) "all groups pass" else "at least one group fails"),
         "")

diag <- readRDS(file.path(hm_dir, paste0(stub, "_diagnostics.rds")))
out <- c(out, "## Latent factors per chain and level", "",
         kable(diag$n_factors), "")

# Posterior of the spatial scale per factor of the spatial level. alpha = 0
# means that factor carries no spatial structure.
m <- readRDS(model_file)
sp_level <- which(map_lgl(m$rL, \(r) !is.null(r$s)))
alpha_tab <- map_dfr(sp_level, \(l) {
  grid <- m$rL[[l]]$alphapw[, 1]
  map_dfr(seq_along(m$postList), \(ch) map_dfr(m$postList[[ch]], \(p)
    tibble(chain = ch, factor = seq_along(p$Alpha[[l]]), alpha = grid[p$Alpha[[l]]]))) |>
    group_by(factor) |>
    summarise(level = m$rLNames[l], mean_alpha = mean(alpha), median_alpha = median(alpha),
              p_alpha_zero = mean(alpha == 0),
              chain_means = paste(round(tapply(alpha, chain, mean), 2), collapse = " / "),
              .groups = "drop")
})
out <- c(out, "## Spatial scale alpha per factor", "",
         "`p_alpha_zero`: posterior probability that the factor is non-spatial. Divergent chain means indicate the split is still not identified.",
         "", kable(alpha_tab), "")

out <- c(out, "## Explanatory fit (in-sample)", "", kable(diag$fit_summary), "")

# WAIC against the one-level models of the alpha sensitivity run.
waic_2lev <- as.numeric(str_match(done, "WAIC = ([0-9.]+)")[, 2])
waic_ref <- list.files(hm_dir, "alpha_S[0-9]_waic\\.csv$", full.names = TRUE) |>
  map_dfr(\(f) read_csv(f, show_col_types = FALSE)) |>
  transmute(model = paste("one level, alpha prior", run), waic, minutes)
waic_tab <- bind_rows(tibble(model = "two levels (this run)", waic = waic_2lev,
                             minutes = as.numeric(str_match(done, "in ([0-9.]+) min")[, 2])),
                      waic_ref)
out <- c(out, "## WAIC", "", "Lower is better; the one-level models have nf = 3 fixed.", "",
         kable(waic_tab, digits = 2), "")

vp_file <- file.path(hm_dir, paste0(stub, "_vp.csv"))
if (file.exists(vp_file)) {
  out <- c(out, "## Variance partitioning (mean over OTUs)", "",
           if (!conv_ok) "**Not interpretable until convergence passes.**" else NULL, "",
           kable(read_csv(vp_file, show_col_types = FALSE)), "")
}

writeLines(out, report_file)
message("Report written: ", report_file, if (conv_ok) " (convergence ok)" else " (CONVERGENCE PROBLEM)")
