# Thu Oct 22 11:12:44 2026 ------------------------------
# Phase 1b: ASV tree with model results and occurrences (ggtree) ---------------
# Three figures on the ML tree of the modelled ASVs (analysis/32), pruned to the
# occurrence model's ASVs where the panel uses model output:
#  1. Responses: posterior mean of each Hmsc coefficient (seed, Didinium,
#     Paramecium, Colpidium, edge), blank where posterior support < 0.95
#     (two-sided), from the converged posterior mode 1 of the 16-chain ASV fit.
#  2. Variance partition per ASV (same mode), as stacked bars.
#  3. Prevalence of each ASV in each landscape (292 patches).
# Usage: Rscript analysis/36_asv_tree_trait_figures.R
# Outputs: output/figures/asv_tree_responses.png, asv_tree_vp.png,
#          asv_tree_prevalence.png

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggtree)
  library(ape)
})
Sys.setenv(PHASE1_DATA = "asv")
source("R/functions.R")
fig <- "output/figures"
# Responses and variance shares from posterior mode 1 of the main model
# (phylogeny and log sequencing depth); "nophylo" as argument uses the model
# without phylogeny or depth.
nophylo <- identical(commandArgs(trailingOnly = TRUE)[1], "nophylo")
stub <- paste0("output/phase1/hmsc/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12",
               if (!nophylo) "_phyloml_depth", "_asv_mode1")
p <- readRDS("data/derived/dada2/phylo_C.rds")
# Drawn: ML tree in substitutions per site, midpoint-rooted (see analysis/33).
ml_tree <- phangorn::midpoint(p$ml_raw)
a <- readRDS("data/derived/dada2/asv_tables.rds")
d <- readRDS(phase1_inputs_file())
tx <- a$asv_tax |>
  mutate(reads = colSums(a$asv)[asv],
         group = case_when(Family %in% "Legionellaceae" ~ "Legionellaceae",
                           Class %in% "Gammaproteobacteria" ~ "other Gammaproteobacteria",
                           Class %in% c("Alphaproteobacteria", "Bacteroidia", "Verrucomicrobiia",
                                        "Planctomycetes", "Actinobacteria") ~ Class,
                           TRUE ~ "other"))
grp_pal <- c(Alphaproteobacteria = "#0072B2", "other Gammaproteobacteria" = "#56B4E9",
             Legionellaceae = "#D55E00", Bacteroidia = "#009E73", Verrucomicrobiia = "#CC79A7",
             Planctomycetes = "#E69F00", Actinobacteria = "#000000", other = "grey70")
base_tree <- \(tr) ggtree(tr, linewidth = 0.2) %<+% tx +
  geom_tippoint(aes(colour = group), size = 0.7) +
  geom_treescale(x = 0, y = -6, width = 0.05, fontsize = 2.8, linesize = 0.4, offset = 2) +
  scale_colour_manual(values = grp_pal, name = "Clade") +
  guides(colour = guide_legend(override.aes = list(size = 3), order = 1))

# 1. Responses ------------------------------------------------------------------------
tr_pa <- keep.tip(ml_tree, colnames(d$Y_pa))
beta <- read_csv(paste0(stub, "_beta_by_otu.csv"), show_col_types = FALSE) |>
  filter(term %in% c("seed", "didinium", "paramecium", "colpidium", "edge")) |>
  mutate(value = if_else(support > 0.95 | support < 0.05, mean, NA_real_),
         term = recode(term, seed = "Seed", didinium = "Didinium", paramecium = "Paramecium",
                       colpidium = "Colpidium", edge = "Edge")) |>
  select(otu, term, value) |>
  pivot_wider(names_from = term, values_from = value) |>
  column_to_rownames("otu")
beta <- beta[, c("Seed", "Paramecium", "Colpidium", "Didinium", "Edge")]
lim <- max(abs(beta), na.rm = TRUE)
g1 <- gheatmap(base_tree(tr_pa), beta, offset = 0.02, width = 0.6, colnames_angle = 90,
               colnames_offset_y = -2, hjust = 1, font.size = 3) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0,
                       limits = c(-lim, lim), na.value = "grey95",
                       name = "Effect on occurrence\n(probit; support > 0.95)") +
  ylim(-14, NA)
ggsave(file.path(fig, paste0("asv_tree_responses", if (nophylo) "_nophylo", ".png")), g1, width = 9, height = 10, dpi = 200, bg = "white")

# 2. Variance partition -----------------------------------------------------------
vp <- read_csv(paste0(stub, "_vp_split_species.csv"), show_col_types = FALSE) |>
  transmute(label = otu, Landscape = landscape, Seed = seed, Didinium = didinium, Prey = prey,
            Edge = edge, `Sequencing depth` = if ("log_depth" %in% names(pick(everything()))) log_depth else 0,
            Space = spatial, `Residual association` = nonspatial) |>
  pivot_longer(-label, names_to = "component", values_to = "share") |>
  mutate(component = factor(component, c("Landscape", "Seed", "Prey", "Didinium", "Edge",
                                         "Sequencing depth", "Space", "Residual association")))
vp_pal <- c(Landscape = "#999999", Seed = "#E69F00", Prey = "#CC79A7", Didinium = "#D55E00",
            Edge = "#F0E442", "Sequencing depth" = "#56B4E9", Space = "#0072B2",
            "Residual association" = "#009E73")
g2 <- base_tree(tr_pa) +
  geom_facet(panel = "Share of variation in occurrence", data = vp, geom = geom_col,
             mapping = aes(x = share, fill = component), orientation = "y", width = 1) +
  scale_fill_manual(values = vp_pal, name = NULL) +
  theme_tree2() + theme(legend.position = "right")
g2 <- facet_widths(g2, widths = c(1, 1.2))
ggsave(file.path(fig, paste0("asv_tree_vp", if (nophylo) "_nophylo", ".png")), g2, width = 11, height = 10, dpi = 200, bg = "white")

# 3. Prevalence per landscape -----------------------------------------------------
counts <- phase1_counts(d$samples$sample_id)
prev <- map(levels(d$samples$land_id), \(L) rowMeans(counts[ml_tree$tip.label, d$samples$land_id == L] > 0)) |>
  set_names(levels(d$samples$land_id)) |> as.data.frame()
rownames(prev) <- ml_tree$tip.label
g3 <- gheatmap(base_tree(ml_tree), prev, offset = 0.02, width = 0.4, colnames_angle = 90,
               colnames_offset_y = -2, hjust = 1, font.size = 3) +
  scale_fill_viridis_c(option = "mako", direction = -1, name = "Prevalence\n(proportion of patches)") +
  ylim(-14, NA)
ggsave(file.path(fig, paste0("asv_tree_prevalence", if (nophylo) "_nophylo", ".png")), g3, width = 9, height = 10, dpi = 200, bg = "white")
