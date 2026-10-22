# Phase 1 — db-RDA and variation partitioning per landscape -------------------
# Bridge to Livingston et al. (2017): bacterial composition partitioned among
# resource (+ patch age in High), predator, prey and space, per landscape.
# Environmental fractions are tested with a torus-translation test that keeps
# Y and space fixed and shifts the whole environmental map of the 10 x 10
# lattice (100 shifts x 8 rotations/reflections - 1 = 799 randomisations),
# preserving the spatial autocorrelation of binary variables.

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(adespatial)
})
set.seed(20261015)

args <- commandArgs(trailingOnly = TRUE)
min_depth <- if (length(args) >= 1) as.numeric(args[1]) else 2000
n_rand <- if (length(args) >= 2) as.integer(args[2]) else 799
out_dir <- "output/phase1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("R/functions.R")
samples <- read_csv("data/derived/samples.csv", show_col_types = FALSE)
counts <- phase1_counts(samples$sample_id)
samples$depth_prok <- colSums(counts)
patches <- read_csv("data/derived/patches_all400.csv", show_col_types = FALSE) |>
  mutate(land_id = paste(disturbance, landscape, sep = "_"))
spatial <- readRDS("data/derived/spatial_lattice.rds")
grid_key <- paste(spatial$grid$x, spatial$grid$y, sep = "_")

ok <- samples |> filter(depth_prok >= min_depth)
rar <- rrarefy(t(counts[, ok$sample_id]), min_depth)

# Environmental blocks for one landscape, in lattice order (100 rows).
env_blocks <- function(L) {
  p <- patches |> filter(land_id == L) |>
    mutate(key = paste(x, y, sep = "_")) |> slice(match(grid_key, key))
  resource <- tibble(seed = as.numeric(p$seed))
  if (str_starts(L, "High")) resource$patch_age <- p$patch_age
  list(
    resource = resource,
    predator = tibble(didinium = as.numeric(p$didinium_jae)),
    prey = tibble(log_para = log1p(p$paramecium), log_colp = log1p(p$colpidium))
  )
}

# 8 symmetries x 100 translations of the lattice (index permutations).
lattice_perms <- function() {
  g <- spatial$grid
  sym <- list(\(x, y) cbind(x, y), \(x, y) cbind(11 - x, y), \(x, y) cbind(x, 11 - y),
              \(x, y) cbind(11 - x, 11 - y), \(x, y) cbind(y, x), \(x, y) cbind(11 - y, x),
              \(x, y) cbind(y, 11 - x), \(x, y) cbind(11 - y, 11 - x))
  out <- list()
  for (s in sym) for (dx in 0:9) for (dy in 0:9) {
    xy <- s(g$x, g$y)
    nx <- (xy[, 1] - 1 + dx) %% 10 + 1
    ny <- (xy[, 2] - 1 + dy) %% 10 + 1
    out[[length(out) + 1]] <- match(paste(nx, ny, sep = "_"), grid_key)
  }
  perms <- unique(out)
  perms[!vapply(perms, \(p) identical(p, seq_len(100)), logical(1))]
}
perms <- lattice_perms()

adjR2 <- function(Y, X) {
  if (is.null(X) || ncol(X) == 0) return(0)
  RsquareAdj(rda(Y, as.matrix(X)))$adj.r.squared
}

# Unique adjusted R2 of block k given all other blocks.
unique_frac <- function(Y, blocks, k) {
  all <- bind_cols(blocks)
  others <- bind_cols(blocks[-k])
  adjR2(Y, all) - adjR2(Y, others)
}

run_landscape <- function(L, transform = c("hellinger", "rclr")) {
  transform <- match.arg(transform)
  s <- ok |> filter(land_id == L)
  idx <- match(paste(s$x, s$y, sep = "_"), grid_key)
  Y <- if (transform == "hellinger") {
    decostand(rar[s$sample_id, ], "hellinger")
  } else {
    m <- t(counts[, s$sample_id]); decostand(m[, colSums(m) > 0], "rclr")
  }
  Y <- Y[, colSums(abs(Y)) > 0]
  eb <- env_blocks(L)
  blocks_full <- eb
  blocks <- map(eb, \(b) b[idx, , drop = FALSE])

  # Space: forward selection of non-torus MEMs, only if the global test is
  # significant (double-stopping criterion).
  mem <- spatial$mem[idx, , drop = FALSE]
  glob <- anova(rda(Y, mem), permutations = how(nperm = 999))
  r2_glob <- RsquareAdj(rda(Y, mem))$adj.r.squared
  sel <- if (glob$`Pr(>F)`[1] <= 0.05) {
    fs <- forward.sel(Y, mem, adjR2thresh = r2_glob, nperm = 999, verbose = FALSE)
    fs$variables
  } else character(0)
  space <- if (length(sel)) mem[, sel, drop = FALSE] else NULL
  blocks_sp <- c(blocks, if (!is.null(space)) list(space = space))

  vp <- if (!is.null(space)) {
    varpart(Y, blocks_sp$resource, blocks_sp$predator, blocks_sp$prey, space)
  } else {
    varpart(Y, blocks_sp$resource, blocks_sp$predator, blocks_sp$prey)
  }
  # Torus-translation test for the unique fraction of each environmental block.
  env_names <- c("resource", "predator", "prey")
  obs <- map_dbl(seq_along(env_names), \(k) unique_frac(Y, blocks_sp, k))
  null <- map(perms[sample(length(perms), min(n_rand, length(perms)))], \(p) {
    shifted <- map(blocks_full, \(b) b[p, , drop = FALSE][idx, , drop = FALSE])
    bl <- c(shifted, if (!is.null(space)) list(space = space))
    map_dbl(seq_along(env_names), \(k) unique_frac(Y, bl, k))
  }) |> do.call(what = rbind)
  p_ttt <- map_dbl(seq_along(env_names), \(k) (sum(null[, k] >= obs[k]) + 1) / (nrow(null) + 1))
  # Classical permutation test of the unique fractions (for comparison).
  p_perm <- map_dbl(seq_along(env_names), \(k) {
    X <- as.matrix(blocks_sp[[k]]); Z <- as.matrix(bind_cols(blocks_sp[-k]))
    anova(rda(Y, X, Z), permutations = how(nperm = 999))$`Pr(>F)`[1]
  })
  space_unique <- if (!is.null(space)) unique_frac(Y, blocks_sp, 4) else NA_real_
  p_space <- if (!is.null(space)) {
    anova(rda(Y, as.matrix(space), as.matrix(bind_cols(blocks))),
          permutations = how(nperm = 999))$`Pr(>F)`[1]
  } else NA_real_

  # Mediation: predator effect total vs. conditional on prey.
  pred_total <- adjR2(Y, blocks$predator)
  pred_direct <- adjR2(Y, bind_cols(blocks$predator, blocks$prey)) - adjR2(Y, blocks$prey)
  # Comparison with the JAE (torus) spatial basis, all positive MEMs.
  memt <- spatial$mem_torus[idx, , drop = FALSE]

  list(
    summary = tibble(
      land_id = L, transform = transform, n = nrow(Y), n_otu = ncol(Y),
      mem_global_r2adj = r2_glob, mem_global_p = glob$`Pr(>F)`[1],
      n_mem_selected = length(sel), mem_selected = paste(sel, collapse = ","),
      total_r2adj = adjR2(Y, bind_cols(blocks_sp)),
      pred_total = pred_total, pred_direct = pred_direct,
      pred_mediated_share = 1 - pred_direct / pred_total,
      space_r2adj_torus_allpos = adjR2(Y, memt),
      space_r2adj_nontorus_allpos = r2_glob
    ),
    unique = tibble(
      land_id = L, transform = transform,
      block = c(env_names, "space"),
      unique_r2adj = c(obs, space_unique),
      p_torus_translation = c(p_ttt, NA), p_permutation = c(p_perm, p_space)
    ),
    fractions = as_tibble(vp$part$indfract, rownames = "fraction") |>
      mutate(land_id = L, transform = transform, .before = 1)
  )
}

lands <- c("No_2", "No_3", "High_2", "High_3")
res <- expand_grid(L = lands, tr = c("hellinger", "rclr")) |>
  pmap(\(L, tr) { message("db-RDA: ", L, " / ", tr); run_landscape(L, tr) })

summ <- map_dfr(res, "summary")
uniq <- map_dfr(res, "unique")
frac <- map_dfr(res, "fractions")
tag <- paste0("_d", min_depth, phase1_tag())
write_csv(summ, file.path(out_dir, paste0("dbrda_summary", tag, ".csv")))
write_csv(uniq, file.path(out_dir, paste0("dbrda_unique", tag, ".csv")))
write_csv(frac, file.path(out_dir, paste0("dbrda_fractions", tag, ".csv")))
saveRDS(res, file.path(out_dir, paste0("dbrda_results", tag, ".rds")))
print(summ, width = Inf)
print(uniq, n = Inf)
