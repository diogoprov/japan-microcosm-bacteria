# Fri Oct 23 09:08:46 2026 ------------------------------
# Phase 1b: the phylogenetic model fitted with Hmsc-HPC as a CRAN-Hmsc object -
# The phylogenetic variant (analysis/42) becomes the main occurrence model
# (decision of 2026-10-23, plan section 60). It was fitted with Hmsc-HPC and
# the development Hmsc-R (3.4-1) with phyloFast; the downstream scripts
# (26, 10, 11, 19, 28, 36) use the CRAN version (3.3.7). This script builds the
# same model in Hmsc 3.3.7 with the phylogenetic correlation matrix C of the
# same tree (phyloFast and C target the same posterior) and imports the HPC
# samples into it with importPosteriorFromHPC(), renaming the two fields whose
# names changed between versions (rhoInd -> rho, alphaInd -> Alpha; both are
# indices into the prior grids, which are identical in the two versions).
# "depth" as argument: the variant with log sequencing depth (plan section 61).
# Usage: PHASE1_DATA=asv Rscript analysis/43_phylo_model_import.R [depth]
# Output: output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_phyloml_asv.rds,
#         output/phase1/extras_asv/hmsc_phylo_rho.csv (posterior of rho, all
#         chains and the chains of each mode, from analysis/26)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})
source("R/hmsc_model.R")
source("R/functions.R")
stopifnot(phase1_source() == "asv", packageVersion("Hmsc") < "3.4")
with_depth <- identical(commandArgs(trailingOnly = TRUE)[1], "depth")
vsfx <- if (with_depth) "_depth" else ""
run_dir <- paste0("output/models/hmsc_hpc_phylo", vsfx)

d <- readRDS(phase1_inputs_file())
p <- readRDS("data/derived/dada2/phylo_C.rds")
a <- seq(0.5, 12, by = 0.5)
m <- build_hmsc_m2_2lev(d, nf_sp = 1, nf_ns = 2, alphapw = cbind(a, 1 / length(a)), C = p$C_ml,
                         depth = with_depth)
post_list <- flatten(map(0:3, \(b) readRDS(file.path(run_dir, sprintf("post_batch%d.rds", b)))[["list"]]))
stopifnot(length(post_list) == 16)
post_list <- map(post_list, \(ch) map(ch, \(s) { s$rho <- s$rhoInd; s$Alpha <- s$alphaInd; s }))
fit <- importPosteriorFromHPC(m, post_list, nSamples = 250, thin = 100, transient = 2500)
saveRDS(fit, sprintf("output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_phyloml%s%s.rds", vsfx, phase1_tag()))

# Check against the import made with Hmsc 3.4-1 (analysis/42): same Beta and rho.
s1 <- fit$postList[[1]][[1]]
message(sprintf("rho chain 1 sample 1: %.2f; Beta[2, 1:3]: %s", s1$rho,
                paste(round(s1$Beta[2, 1:3], 3), collapse = " ")))

# Posterior of rho (all chains, and by posterior mode when analysis/26 has run).
rho <- map(fit$postList, \(ch) map_dbl(ch, "rho"))
modes_file <- sprintf("output/phase1/hmsc/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_phyloml%s%s_modes_by_chain.csv", vsfx, phase1_tag())
by_chain <- if (file.exists(modes_file)) read_csv(modes_file, show_col_types = FALSE) else tibble(chain = 1:16, mode = NA)
rho_tab <- bind_rows(tibble(set = "all", r = list(unlist(rho))),
                     by_chain |> filter(!is.na(mode)) |> group_by(set = paste0("mode", mode)) |>
                       summarise(r = list(unlist(rho[chain])), .groups = "drop")) |>
  mutate(mean = map_dbl(r, mean), lower = map_dbl(r, quantile, 0.025), upper = map_dbl(r, quantile, 0.975),
         p_zero = map_dbl(r, \(x) mean(x == 0)), .keep = "unused")
write_csv(rho_tab, file.path(paste0("output/phase1/extras", phase1_tag()), paste0("hmsc_phylo", vsfx, "_rho.csv")))
print(rho_tab)
