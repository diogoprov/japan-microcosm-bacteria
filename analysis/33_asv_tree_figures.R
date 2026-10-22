# Thu Oct 22 10:58:30 2026 ------------------------------
# Phase 1b: figures of the ASV tree (analysis/32) ------------------------------
# Circular ML tree with clades highlighted (maximal clades with >= 3 ASVs, >= 90%
# of one class; Legionellaceae shown apart) and tip size = share of reads;
# rectangular tree next to the most variable 150 alignment columns (msaplot).
# Usage: Rscript analysis/33_asv_tree_figures.R
# Outputs: output/figures/asv_tree_ml.png, output/figures/asv_tree_msa.png

suppressMessages({library(tidyverse); library(ggtree); library(ape)})
# Drawn: the ML tree with branch lengths in substitutions per site, rooted at
# the midpoint (the ultrametric version used by Hmsc has relative units only).
p <- readRDS("data/derived/dada2/phylo_C.rds"); tr <- phangorn::midpoint(p$ml_raw)
a <- readRDS("data/derived/dada2/asv_tables.rds")
tx <- a$asv_tax |> mutate(reads = colSums(a$asv)[asv]) |> filter(asv %in% tr$tip.label) |>
  mutate(share = reads / sum(colSums(a$asv)),
         group = case_when(Family %in% "Legionellaceae" ~ "Legionellaceae",
                           Class %in% "Gammaproteobacteria" ~ "other Gammaproteobacteria",
                           TRUE ~ Class),
         lab = paste0(asv, " ", coalesce(Genus, Family)))
# Clades to highlight: maximal clades with >= 3 ASVs of which >= 90% belong
# to one group (a group can be split into several clades if not monophyletic).
grp_of <- setNames(tx$group, tx$asv)
nodes <- (Ntip(tr) + 1):(Ntip(tr) + tr$Nnode)
cand <- map_dfr(nodes, \(n) {
  tips <- extract.clade(tr, n)$tip.label
  tab <- sort(table(grp_of[tips]), decreasing = TRUE)
  tibble(node = n, n = length(tips), group = names(tab)[1], purity = tab[[1]] / length(tips))
}) |> filter(n >= 3, purity >= 0.9, !is.na(group))
anc <- \(n) { a <- integer(0); repeat { e <- which(tr$edge[, 2] == n); if (!length(e)) break; n <- tr$edge[e, 1]; a <- c(a, n) }; a }
clades <- cand |> rowwise() |> filter(!any(anc(node) %in% cand$node[cand$group == group])) |> ungroup()
print(clades |> count(group, wt = n, name = "asvs_highlighted"))
pal <- c(Alphaproteobacteria = "#0072B2", "other Gammaproteobacteria" = "#56B4E9", Legionellaceae = "#D55E00",
         Bacteroidia = "#009E73", Verrucomicrobiia = "#CC79A7", Planctomycetes = "#E69F00", Phycisphaerae = "#F0E442",
         Actinobacteria = "#000000", Bdellovibrionia = "#999999", Polyangiia = "#7F3C8D")
pal <- pal[intersect(names(pal), unique(clades$group))]
g <- ggtree(tr, layout = "circular", linewidth = 0.25, colour = "grey35") %<+% tx +
  geom_hilight(data = clades, aes(node = node, fill = group), alpha = 0.25, extend = 0.12) +
  geom_tippoint(aes(size = share), colour = "grey15", alpha = 0.7) +
  # Scale bar drawn radially in the empty sector between Legionellaceae and Alphaproteobacteria.
  geom_treescale(x = 0.55, y = round(0.70 * Ntip(tr)), width = 0.1, fontsize = 2.8, linesize = 0.5, offset = 4) +
  geom_tiplab2(aes(subset = isTip & share > 0.02, label = lab), size = 2.4, offset = 0.03) +
  scale_fill_manual(values = pal, name = NULL) +
  scale_size_area(max_size = 6, breaks = c(0.001, 0.01, 0.1, 0.5), labels = c("0.1%", "1%", "10%", "50%"),
                  name = "Share of reads") +
  theme(legend.position = "right", legend.text = element_text(size = 8))
ggsave("output/figures/asv_tree_ml.png", g, width = 9.5, height = 8, dpi = 200, bg = "white")

# Tree + alignment (msaplot), restricted to the most variable 150 columns.
aln <- Biostrings::readDNAStringSet("data/derived/dada2/phylogeny/asv_aln.fasta")
mat <- as.matrix(aln)
ent <- apply(mat, 2, \(x) { f <- table(x[x != "-"]) / sum(x != "-"); -sum(f * log2(f)) })
w <- stats::filter(ent, rep(1 / 150, 150), sides = 1)
end <- which.max(w); win <- c(end - 149, end)
r <- ggtree(tr, linewidth = 0.2) %<+% tx +
  geom_tippoint(aes(colour = group), size = 0.8) +
  geom_treescale(x = 0, y = -6, width = 0.05, fontsize = 2.8, linesize = 0.4, offset = 2) +
  scale_colour_manual(values = pal, na.value = "grey70", name = "Clade") +
  guides(colour = guide_legend(override.aes = list(size = 3)))
m <- msaplot(r, aln, offset = 0.06, width = 2.5, window = win) +
  scale_fill_manual(values = c(a = "#009E73", c = "#0072B2", g = "#E69F00", t = "#D55E00", "-" = "white",
                               A = "#009E73", C = "#0072B2", G = "#E69F00", T = "#D55E00"),
                    breaks = c("a", "c", "g", "t"), labels = c("A", "C", "G", "T"), name = "Base") +
  labs(caption = sprintf("Alignment columns %d-%d of %d (the 150-column window with the highest mean Shannon entropy)",
                         win[1], win[2], ncol(mat))) +
  theme(legend.position = "right", legend.text = element_text(size = 8))
ggsave("output/figures/asv_tree_msa.png", m, width = 12, height = 9, dpi = 200, bg = "white")
