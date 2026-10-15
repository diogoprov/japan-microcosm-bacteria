# Phase 1 — spatial predictors --------------------------------------------------
# MEMs built on the full 10 x 10 lattice (dispersal involved all 100 patches,
# sequenced or not), rook neighbourhood, binary weights. Non-torus is the
# primary version; torus = TRUE reproduces the JAE 2017 choice.

suppressPackageStartupMessages({
  library(tidyverse)
  library(spdep)
  library(adespatial)
})

grid <- expand_grid(x = 1:10, y = 1:10)
coords <- as.matrix(grid)

build_mem <- function(torus) {
  # Rook neighbours; with torus = TRUE opposite edges are also adjacent.
  wrap <- \(d) if (torus) pmin(d, 10 - d) else d
  nb <- lapply(seq_len(nrow(grid)), \(i) {
    dx <- wrap(abs(grid$x - grid$x[i]))
    dy <- wrap(abs(grid$y - grid$y[i]))
    which(dx + dy == 1)
  })
  class(nb) <- "nb"
  attr(nb, "region.id") <- paste(grid$x, grid$y, sep = "_")
  lw <- nb2listw(nb, style = "B")
  m <- mem(lw, MEM.autocor = "positive")
  list(mem = as.data.frame(m), moran = attr(m, "values"), lw = lw,
       n_neigh = card(nb))
}

sp_nontorus <- build_mem(torus = FALSE)
sp_torus <- build_mem(torus = TRUE)
stopifnot(all(sp_torus$n_neigh == 4), all(sp_nontorus$n_neigh %in% 2:4))

spatial <- list(
  grid = grid |> mutate(n_neigh = sp_nontorus$n_neigh),
  mem = sp_nontorus$mem, moran = sp_nontorus$moran, lw = sp_nontorus$lw,
  mem_torus = sp_torus$mem, lw_torus = sp_torus$lw
)
saveRDS(spatial, "data/derived/spatial_lattice.rds")
message("Positive MEMs: non-torus = ", ncol(spatial$mem),
        "; torus = ", ncol(spatial$mem_torus))
