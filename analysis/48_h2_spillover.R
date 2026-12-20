# Sun Dec 20 00:20:00 2026 ------------------------------
# Phase 1d: does the top predator spill over to neighbouring patches? (H2) ----
# Hypothesis H2 of the Introduction (C. Cuellar-Gempeler draft, 16/12/2026):
# predator-free patches adjacent to patches occupied by Didinium differ from
# those farther away. Plan: docs/phase1_plan.md §64.
#
# Design. Unit: patches without an established Didinium population at week 6
# (didinium_jae = FALSE, as in the occurrence models). Exposure: number of the
# four rook neighbours with established Didinium at week 6 (main), and the
# number of neighbour-weeks with established Didinium from week 3 to week 6
# (sensitivity: Didinium populations come and go). Neighbours are counted on
# all 400 patches, sequenced or not, since a neighbour can hold Didinium even
# if its own bacteria were not sequenced. Edges are not wrapped (the lattice
# was not a torus).
#   1. Bacteria: pooled db-RDA of the Didinium-free patches, Hellinger and
#      robust CLR of the rarefied counts, as in analysis/29: marginal test of
#      the neighbour term with seed, prey, edge and Condition(landscape),
#      permutations within landscapes (999). Spatial check: the same model
#      also conditioned on the five broad-scale MEMs of each landscape, so that
#      the neighbour term cannot borrow smooth spatial structure.
#   2. Mechanism: the spillover can reach the bacteria only through the prey,
#      so we ask whether Didinium neighbours reduce the week-6 Paramecium (and
#      Colpidium) of predator-free patches: hurdle negative binomial in brms,
#      same priors and baseline as analysis/47, on all Didinium-free patches of
#      the four landscapes (prey counts exist for unsequenced patches too).
# Decision rule (fixed before the run): H2 is supported for the bacteria if the
# neighbour term has P < 0.05 under both transformations and keeps P < 0.05
# with the MEMs; the prey route is supported if the 95% interval of the
# neighbour coefficient in the count or the zero part excludes zero.
# Limits: Didinium disperses, so a neighbour of an occupied patch has often
# been colonised and lost it; bacteria also disperse, so a neighbour effect can
# also be shared spatial structure (hence the MEM check). Disturbance has n = 2
# landscapes per level, and Didinium nearly vanished from the disturbed ones.
# Usage: PHASE1_DATA=asv Rscript analysis/48_h2_spillover.R [cores]
# Run time (estimate): a few minutes (db-RDA permutations + 2 brms fits).
# Output: output/phase1/extras_asv/h2_*.csv, output/models/h2_*.rds

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(brms)
  library(posterior)
})

# ⚙️ Settings ----
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
n_cores <- if (length(args)) as.integer(args[1]) else 4L
n_perm <- 999          # permutations of the db-RDA tests
n_mem <- 5             # broad-scale MEMs per landscape in the spatial check
seed <- 20261220       # seed for permutations and MCMC
set.seed(seed)
ts_log <- \(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), "|", ..., "\n")

# 📁 Paths ----
# ==============================================================================
source("R/functions.R")
out_dir <- paste0("output/phase1/extras", phase1_tag())
d <- readRDS(phase1_inputs_file())
all400 <- read_csv("data/derived/patches_all400.csv", show_col_types = FALSE) |>
  mutate(land_id = paste(disturbance, landscape, sep = "_"))

# 1. Neighbour exposure to Didinium (all 400 patches) ----
# ==============================================================================
est_cols <- paste0("didinium_est_w", 3:6)
nb_tab <- all400 |>
  group_by(land_id) |>
  group_modify(\(g, k) {
    rook <- outer(g$x, g$x, \(a, b) abs(a - b)) + outer(g$y, g$y, \(a, b) abs(a - b)) == 1
    est <- as.matrix(g[est_cols]) * 1
    est[is.na(est)] <- 0   # weeks without a Didinium count: not established
    g |> mutate(nb_didinium = as.vector(rook %*% (g$didinium_jae * 1)),
                nb_weeks = as.vector(rook %*% rowSums(est)),
                edge = as.numeric(x %in% c(1, 10) | y %in% c(1, 10)))
  }) |>
  ungroup()
ts_log("🧮 neighbour exposure computed for", nrow(nb_tab), "patches")

# 2. Bacteria: db-RDA of the Didinium-free sequenced patches ----
# ==============================================================================
s <- d$samples |> left_join(select(nb_tab, patch_id, nb_didinium, nb_weeks), by = "patch_id")
stopifnot(!anyNA(s$nb_didinium))
keep <- d$env$didinium == 0
X <- d$env[keep, ] |>
  mutate(nb_didinium = s$nb_didinium[keep], nb_weeks = s$nb_weeks[keep])
mem_cols <- unlist(map(levels(d$env$land_id), \(L) paste0(L, "_MEM", seq_len(n_mem))))
M <- as.data.frame(d$mem[keep, mem_cols])
X <- bind_cols(X, M)
rar <- d$rarefied_counts[s$sample_id, ][keep, ]
ts_log("🦠", nrow(X), "Didinium-free sequenced patches; neighbours with Didinium:",
       paste(names(table(X$nb_didinium)), table(X$nb_didinium), sep = ":", collapse = " "))

mem_term <- paste0("Condition(land_id + ", paste(mem_cols, collapse = " + "), ")")
fits <- list(
  nb = "~ nb_didinium + seed + paramecium + colpidium + edge + Condition(land_id)",
  nb_weeks = "~ nb_weeks + seed + paramecium + colpidium + edge + Condition(land_id)",
  nb_mem = paste("~ nb_didinium + seed + paramecium + colpidium + edge +", mem_term),
  # Spillover through the prey is part of the total effect: leave them out.
  nb_noprey = "~ nb_didinium + seed + edge + Condition(land_id)"
)
dbrda <- map_dfr(c(hellinger = "hellinger", rclr = "rclr"), \(tr) {
  Y <- decostand(rar, tr)
  imap_dfr(fits, \(f, nm) {
    f <- as.formula(paste("Y", f))
    environment(f) <- environment()
    fit <- rda(f, data = X)
    a <- anova(fit, by = "margin", permutations = how(blocks = X$land_id, nperm = n_perm))
    tibble(transform = tr, model = nm, term = rownames(a), df = a$Df,
           variance = a$Variance, F = a$F, p = a$`Pr(>F)`)
  })
}) |>
  filter(term != "Residual")
write_csv(dbrda, file.path(out_dir, "h2_dbrda.csv"))
ts_log("✅ db-RDA done")
print(dbrda |> filter(str_starts(term, "nb")), n = Inf)

# 3. Prey route: Didinium neighbours and the prey of predator-free patches ----
# ==============================================================================
z <- \(v) as.numeric(scale(v))
prey <- nb_tab |>
  filter(!didinium_jae, !is.na(para_w6), !is.na(colp_w6)) |>
  mutate(land_id = factor(land_id), seed = as.numeric(seed),
         inoc = factor(c("para", "colp", "none")[inoc_sp_code], c("none", "para", "colp")),
         nb_z = z(nb_didinium), colp_z = z(log1p(colp_w6)), para_z = z(log1p(para_w6)))
ts_log("🦐", nrow(prey), "Didinium-free patches (all four landscapes) for the prey models")

priors <- c(prior(normal(0, 1), class = b),
            prior(student_t(3, 0, 2.5), class = Intercept),
            prior(normal(0, 1.5), class = b, dpar = hu),
            prior(logistic(0, 1), class = Intercept, dpar = hu),
            prior(exponential(1), class = shape))
spec <- list(para = list(resp = "para_w6", other = "colp_z"),
             colp = list(resp = "colp_w6", other = "para_z"))
prey_res <- imap_dfr(spec, \(sp, nm) {
  rhs <- paste(c("nb_z", "land_id", "seed", "edge", "inoc", sp$other), collapse = " + ")
  f <- bf(as.formula(paste(sp$resp, "~", rhs)), as.formula(paste("hu ~", rhs)))
  fit <- brm(f, data = prey, family = hurdle_negbinomial(), prior = priors,
             chains = 4, cores = n_cores, iter = 3000, warmup = 1500, seed = seed,
             control = list(adapt_delta = 0.95), backend = "cmdstanr", refresh = 0,
             file = paste0("output/models/h2_prey_", nm, phase1_tag()), file_refit = "on_change")
  dr <- as_draws_df(fit)
  sm <- summarise_draws(dr)
  np <- nuts_params(fit)
  ts_log("🔎", nm, "max R-hat", round(max(sm$rhat, na.rm = TRUE), 3),
         "| min bulk ESS", round(min(sm$ess_bulk, na.rm = TRUE)),
         "| divergences", sum(np$Value[np$Parameter == "divergent__"]))
  tibble(species = nm, part = c("count", "zero"),
         term = c("b_nb_z", "b_hu_nb_z")) |>
    mutate(mean = map_dbl(term, \(t) mean(dr[[t]])),
           lo = map_dbl(term, \(t) quantile(dr[[t]], 0.025)),
           hi = map_dbl(term, \(t) quantile(dr[[t]], 0.975)),
           max_rhat = max(sm$rhat, na.rm = TRUE),
           min_ess_bulk = min(sm$ess_bulk, na.rm = TRUE),
           divergences = sum(np$Value[np$Parameter == "divergent__"]),
           n = nrow(prey))
})
write_csv(prey_res, file.path(out_dir, "h2_prey.csv"))
print(prey_res)
ts_log("🏁 done")
