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

# Spatial CV folds: 5 x 5 quadrants within each landscape; each fold holds out
# one quadrant per landscape, rotating quadrants across landscapes so every
# training set contains all four landscapes.
spatial_folds <- function(samples) {
  q <- (samples$x > 5) * 2 + (samples$y > 5) + 1
  L <- as.integer(samples$land_id)
  ((q + L - 2) %% 4) + 1
}
