# Phase 1: variance partitioning with the random component split by factor --
# Replicates Hmsc::computeVariancePartitioning (fixed groups + random level)
# but splits the sample-level random part into the spatial latent factor(s)
# (alpha > 0) and the non-spatial factors (alpha = 0, i.e. codistribution).
# Also computes an exploratory site-level analogue for the internal-structure
# approach: for each site, the share of squared deviations of the linear
# predictor (around each OTU's mean) contributed by each component.
# Works for one random level (factors split by their alpha) and for the
# two-level models of analysis/14 (all factors of a level with sData and
# alpha > 0 count as spatial). Eta rows are in the order of the unit levels,
# not of the sampling units, so they are mapped with m$Pi (before 2026-10-17
# they were not, and the site-level output was misaligned; section 35).
# Moran's eigenvector maps entered as fixed effects (columns "MEM_*",
# analysis/27) form their own group ("space_mem"); at the site level their
# contribution counts as spatial, the other fixed effects as fixed.
# Prevalence for a response with missing values (abundance conditional on
# presence) is the proportion of non-missing values.
# Usage: Rscript analysis/11_hmsc_vp_split.R <model.rds>

suppressPackageStartupMessages({
  library(tidyverse)
  library(Hmsc)
})

args <- commandArgs(trailingOnly = TRUE)
model_file <- if (length(args)) args[1] else
  "output/models/hmsc_m2_pa_s250_t100_tr2500_c4_nf3.rds"
m <- readRDS(model_file)
stub <- sub("\\.rds$", "", basename(model_file))
out_dir <- "output/phase1/hmsc"

X <- m$X
# Fixed-effect groups from the column names (prey columns may be absent).
gcol <- case_when(colnames(X) == "(Intercept)" | str_starts(colnames(X), "land_id") ~ "landscape",
                  colnames(X) %in% c("paramecium", "colpidium") ~ "prey",
                  str_starts(colnames(X), "MEM_") ~ "space_mem",
                  TRUE ~ colnames(X))
gnames <- unique(gcol)
group <- match(gcol, gnames)
cM <- cov(X)
is_mem <- str_starts(colnames(X), "MEM_")
post <- poolMcmcChains(m$postList)
ns <- m$ns; ny <- m$ny
centre <- \(z) sweep(z, 2, colMeans(z))

sp_acc <- matrix(0, ns, length(gnames) + 2,
                 dimnames = list(m$spNames, c(gnames, "spatial", "nonspatial")))
site_acc <- matrix(0, ny, 3, dimnames = list(rownames(m$Y), c("fixed", "spatial", "nonspatial")))
check_random <- numeric(ns)

for (p in post) {
  B <- p$Beta
  # Stack the factors of all levels, with Eta rows in sampling-unit order.
  L <- do.call(rbind, p$Lambda)
  E <- do.call(cbind, map(seq_len(m$nr), \(r) p$Eta[[r]][m$Pi[, r], , drop = FALSE]))
  is_sp <- unlist(map(seq_len(m$nr), \(r) if (is.null(m$rL[[r]]$s))
    rep(FALSE, nrow(p$Lambda[[r]])) else m$rL[[r]]$alphapw[p$Alpha[[r]], 1] > 0))
  fixed <- colSums(B * (cM %*% B))                      # t(b) cM b per OTU
  split <- sapply(seq_along(gnames), \(k) {
    s <- group == k
    colSums(B[s, , drop = FALSE] * (cM[s, s] %*% B[s, , drop = FALSE]))
  })
  split <- split / rowSums(split)
  r_sp <- colSums(L[is_sp, , drop = FALSE]^2)
  r_ns <- colSums(L[!is_sp, , drop = FALSE]^2)
  tot <- fixed + r_sp + r_ns
  sp_acc <- sp_acc + cbind((fixed / tot) * split, r_sp / tot, r_ns / tot)
  check_random <- check_random + (r_sp + r_ns) / tot

  # Site-level: squared deviations of each component's linear predictor.
  f <- centre(X[, !is_mem, drop = FALSE] %*% B[!is_mem, , drop = FALSE])
  e_sp <- centre(E[, is_sp, drop = FALSE] %*% L[is_sp, , drop = FALSE] +
                   X[, is_mem, drop = FALSE] %*% B[is_mem, , drop = FALSE])
  e_ns <- centre(E[, !is_sp, drop = FALSE] %*% L[!is_sp, , drop = FALSE])
  d <- cbind(rowSums(f^2), rowSums(e_sp^2), rowSums(e_ns^2))
  site_acc <- site_acc + d / rowSums(d)
}
n <- length(post)
species <- as_tibble(sp_acc / n, rownames = "otu") |>
  mutate(prevalence = if (anyNA(m$Y)) colMeans(!is.na(m$Y)) else colMeans(m$Y))
sites <- as_tibble(site_acc / n, rownames = "sample_id")

# Check against Hmsc's own partition (random total and fixed groups).
vp <- computeVariancePartitioning(m, group = group, groupnames = gnames)
chk <- tibble(
  component = c(gnames, "random (spatial + nonspatial)"),
  hmsc = c(rowMeans(vp$vals[gnames, , drop = FALSE]),
           mean(colSums(vp$vals[str_starts(rownames(vp$vals), "Random"), , drop = FALSE]))),
  this_script = c(colMeans(species[gnames]), mean(species$spatial + species$nonspatial))
)
write_csv(species, file.path(out_dir, paste0(stub, "_vp_split_species.csv")))
write_csv(sites, file.path(out_dir, paste0(stub, "_vp_split_sites.csv")))
write_csv(chk, file.path(out_dir, paste0(stub, "_vp_split_check.csv")))
print(chk, n = Inf)
print(summarise(species, across(c(all_of(gnames), spatial, nonspatial), mean)), width = Inf)
print(summarise(sites, across(c(fixed, spatial, nonspatial), list(mean = mean, sd = sd))), width = Inf)
