# Shared constructor for the Phase 1 Hmsc presence/absence model (M2) --------
# Fixed effects: landscape, seed, Didinium, prey abundances, lattice edge.
# Random: sample-level latent factors with spatial structure; landscapes are
# shifted 100 coordinate units apart so dependence acts only within each one.
# nf_max caps the number of latent factors; alphapw (two-column matrix:
# alpha value, prior probability) overrides the default spatial-scale grid.

build_hmsc_m2 <- function(d, nf_max = Inf, alphapw = NULL) {
  s <- d$samples
  X <- d$env[, c("land_id", "seed", "didinium", "paramecium", "colpidium", "edge")]
  xy <- data.frame(x = s$x + (as.integer(s$land_id) - 1) * 100, y = s$y)
  rownames(xy) <- s$sample_id
  rl <- Hmsc::HmscRandomLevel(sData = xy)
  pr <- list(rL = rl)
  if (is.finite(nf_max)) pr <- c(pr, list(nfMax = nf_max, nfMin = min(2, nf_max)))
  if (!is.null(alphapw)) pr <- c(pr, list(alphapw = alphapw))
  if (length(pr) > 1) rl <- do.call(Hmsc::setPriors, pr)
  Hmsc::Hmsc(Y = d$Y_pa, XData = X,
             XFormula = ~ land_id + seed + didinium + paramecium + colpidium + edge,
             studyDesign = data.frame(sample = factor(s$sample_id)),
             ranLevels = list(sample = rl), distr = "probit")
}

# Same fixed effects, but two random levels on the same sampling units: a
# spatial level (latent factors with spatial structure, nf_sp factors) and a
# non-spatial level (residual co-distribution, nf_ns factors). The spatial
# level is listed first. prey = FALSE drops the prey abundances (model M1a,
# the total effect of Didinium for the cascade test, Q1). C: optional
# phylogenetic correlation matrix of the species (analysis/32). depth = TRUE
# adds log sequencing depth as a covariate (detection depends on depth).
build_hmsc_m2_2lev <- function(d, nf_sp = 2, nf_ns = 3, alphapw = NULL, prey = TRUE, C = NULL,
                               depth = FALSE) {
  s <- d$samples
  xvars <- c("land_id", "seed", "didinium", if (prey) c("paramecium", "colpidium"), "edge",
             if (depth) "log_depth")
  X <- d$env
  if (depth) X$log_depth <- log(s$depth_prok)
  X <- X[, xvars]
  xy <- data.frame(x = s$x + (as.integer(s$land_id) - 1) * 100, y = s$y)
  rownames(xy) <- s$sample_id
  rl_sp <- Hmsc::HmscRandomLevel(sData = xy)
  pr <- list(rL = rl_sp, nfMax = nf_sp, nfMin = min(2, nf_sp))
  if (!is.null(alphapw)) pr$alphapw <- alphapw
  rl_sp <- do.call(Hmsc::setPriors, pr)
  rl_ns <- Hmsc::HmscRandomLevel(units = s$sample_id)
  rl_ns <- Hmsc::setPriors(rl_ns, nfMax = nf_ns, nfMin = min(2, nf_ns))
  study <- data.frame(space = factor(s$sample_id), sample = factor(s$sample_id))
  Hmsc::Hmsc(Y = d$Y_pa, XData = X, XFormula = reformulate(xvars),
             C = if (is.null(C)) NULL else C[colnames(d$Y_pa), colnames(d$Y_pa)],
             studyDesign = study, ranLevels = list(space = rl_sp, sample = rl_ns),
             distr = "probit")
}

# Spatial CV folds: 5 x 5 quadrants within each landscape; each fold holds out
# one quadrant per landscape, rotating quadrants across landscapes so every
# training set contains all four landscapes.
spatial_folds <- function(samples) {
  q <- (samples$x > 5) * 2 + (samples$y > 5) + 1
  L <- as.integer(samples$land_id)
  ((q + L - 2) %% 4) + 1
}

# General two-level constructor for model variants (analysis/24): any
# response matrix Y, predictor data X (rows = samples, same order as
# samples) and fixed-effect formula; same random structure as
# build_hmsc_m2_2lev.
build_hmsc_2lev_custom <- function(Y, X, formula, samples, nf_sp = 1, nf_ns = 2, alphapw = NULL) {
  s <- samples
  xy <- data.frame(x = s$x + (as.integer(s$land_id) - 1) * 100, y = s$y)
  rownames(xy) <- s$sample_id
  rl_sp <- Hmsc::HmscRandomLevel(sData = xy)
  pr <- list(rL = rl_sp, nfMax = nf_sp, nfMin = min(2, nf_sp))
  if (!is.null(alphapw)) pr$alphapw <- alphapw
  rl_sp <- do.call(Hmsc::setPriors, pr)
  rl_ns <- Hmsc::HmscRandomLevel(units = s$sample_id)
  rl_ns <- Hmsc::setPriors(rl_ns, nfMax = nf_ns, nfMin = min(2, nf_ns))
  study <- data.frame(space = factor(s$sample_id), sample = factor(s$sample_id))
  Hmsc::Hmsc(Y = Y, XData = X, XFormula = formula, studyDesign = study,
             ranLevels = list(space = rl_sp, sample = rl_ns), distr = "probit")
}
