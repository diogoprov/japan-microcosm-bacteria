# Wed Oct 21 21:40:12 2026 ------------------------------
# Phase 1b: do the DADA2 ASVs reproduce the original OTU table? ----------------
# Validation criteria fixed beforehand (docs/phase1_plan.md section 48), for
# three tables on the 290 Phase 1 patches: ASVs, ASVs clustered at 97%
# identity (DECIPHER) and the original OTUs.
#  1. Depth per sample (from analysis/30, read_tracking.csv).
#  2. Composition: Procrustes (PROTEST) and Mantel between Hellinger
#     distances, within each landscape and pooled; acceptable if r >= 0.8.
#  3. Relative abundance by class and of Legionellaceae, per sample.
#  4. Quick ecological results: pooled db-RDA (landscape as condition,
#     permutations within landscapes) with the Phase 1 predictors.
# Usage: Rscript analysis/31_asv_vs_otu.R [cores]

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(DECIPHER)
})
args <- commandArgs(trailingOnly = TRUE)
cores <- as.integer(if (length(args) >= 1) args[1] else "4")
set.seed(20261021)
out_dir <- "output/phase1/dada2"
d <- readRDS("data/derived/phase1_inputs.rds")
s <- d$samples
ids <- sub("\\.merged$", "", s$sample_id)
depth <- 2000

# ASV table, without chloroplasts, mitochondria and ASVs unclassified at
# kingdom level. ASVs are named by abundance rank; sequences are kept.
seqtab <- readRDS("data/derived/dada2/seqtab_nochim.rds")
tax <- readRDS("data/derived/dada2/taxonomy.rds")$tax
keep <- !is.na(tax[, "Kingdom"]) & !(tax[, "Order"] %in% "Chloroplast") & !(tax[, "Family"] %in% "Mitochondria")
asv <- seqtab[, keep]
asv_tax <- as_tibble(tax[keep, ]) |> mutate(seq = colnames(asv))
ord <- order(colSums(asv), decreasing = TRUE)
asv <- asv[, ord]
asv_tax <- asv_tax[ord, ] |> mutate(asv = sprintf("ASV%04d", seq_along(seq)), .before = 1)
colnames(asv) <- asv_tax$asv
stopifnot(all(ids %in% rownames(asv)))

# 97% clusters of ASVs (DECIPHER::Clusterize, cutoff 0.03).
dna <- Biostrings::DNAStringSet(asv_tax$seq)
names(dna) <- asv_tax$asv
cl <- Clusterize(dna, cutoff = 0.03, processors = cores, verbose = FALSE)
asv_tax$cluster97 <- sprintf("C97_%04d", cl$cluster)
c97 <- t(rowsum(t(asv), asv_tax$cluster97))

# OTU table (curated prokaryotic OTUs, analysis/01).
otu <- t(readRDS("data/derived/otu_counts_prokaryote.rds"))
rownames(otu) <- sub("\\.merged$", "", rownames(otu))
otu_tax <- read_csv("data/derived/taxonomy.csv", show_col_types = FALSE) |>
  mutate(class = str_split_i(silva_hierarchy, ";", 3),
         family = str_split_i(silva_hierarchy, ";", 5))

tabs <- list(asv = asv[ids, ], asv97 = c97[ids, ], otu = otu[ids, ])
rar <- map(tabs, \(x) { x <- x[, colSums(x) > 0]; r <- rrarefy(x, depth); r[, colSums(r) > 0] })
size <- imap_dfr(tabs, \(x, nm) tibble(table = nm, taxa = sum(colSums(x) > 0),
                                       taxa_rarefied = ncol(rar[[nm]]),
                                       median_richness = median(rowSums(rar[[nm]] > 0))))

# 2. Composition: Procrustes and Mantel on Hellinger distances.
hel <- map(rar, \(x) decostand(x, "hellinger"))
pairs <- list(c("asv", "otu"), c("asv97", "otu"), c("asv", "asv97"))
groups <- c(list(pooled = seq_along(ids)), split(seq_along(ids), as.character(s$land_id)))
comp <- map_dfr(pairs, \(p) imap_dfr(groups, \(i, g) {
  a <- hel[[p[1]]][i, ]; b <- hel[[p[2]]][i, ]
  pr <- protest(prcomp(a)$x[, 1:10], prcomp(b)$x[, 1:10], permutations = 999)
  mt <- mantel(dist(a), dist(b), permutations = 999)
  tibble(x = p[1], y = p[2], group = g, n = length(i),
         procrustes_r = pr$t0, procrustes_p = pr$signif, mantel_r = mt$statistic, mantel_p = mt$signif)
}))

# 3. Relative abundance by class and of Legionellaceae, per sample.
rel <- \(x) sweep(x, 1, rowSums(x), "/")
by_taxon <- \(x, lab) t(rowsum(t(rel(x)), lab))
cls_asv <- by_taxon(tabs$asv, coalesce(asv_tax$Class, "unclassified"))
cls_otu <- by_taxon(tabs$otu, coalesce(otu_tax$class[match(colnames(otu), otu_tax$otu)], "unclassified"))
common <- intersect(colnames(cls_asv), colnames(cls_otu))
class_cmp <- map_dfr(common, \(k) tibble(class = k, mean_asv = mean(cls_asv[, k]), mean_otu = mean(cls_otu[, k]),
                                         cor_samples = suppressWarnings(cor(cls_asv[, k], cls_otu[, k])))) |>
  arrange(desc(mean_asv))
leg_asv <- rowSums(rel(tabs$asv)[, asv_tax$Family %in% "Legionellaceae", drop = FALSE])
leg_otu <- rowSums(rel(tabs$otu)[, otu_tax$family[match(colnames(otu), otu_tax$otu)] %in% "Legionellaceae", drop = FALSE])
legion <- tibble(mean_asv = mean(leg_asv), mean_otu = mean(leg_otu), cor_samples = cor(leg_asv, leg_otu),
                 top_asv_share = mean(rel(tabs$asv)[, "ASV0001"]), top_asv_family = asv_tax$Family[1])

# 4. Pooled db-RDA with the Phase 1 predictors (as in analysis/22).
X <- d$env |> mutate(land_id = s$land_id)
dbrda <- map_dfr(names(rar), \(nm) map_dfr(c("hellinger", "rclr"), \(tr) {
  Y <- decostand(rar[[nm]], tr)
  fit <- rda(Y ~ seed + didinium + paramecium + colpidium + edge + Condition(land_id), data = X)
  a <- anova(fit, by = "margin", permutations = how(blocks = X$land_id, nperm = 999))
  tibble(table = nm, transform = tr, term = rownames(a), F = a$F, p = a$`Pr(>F)`,
         r2adj_model = RsquareAdj(fit)$adj.r.squared)
})) |> filter(term != "Residual")

write_csv(size, file.path(out_dir, "validation_table_sizes.csv"))
write_csv(comp, file.path(out_dir, "validation_composition.csv"))
write_csv(class_cmp, file.path(out_dir, "validation_classes.csv"))
write_csv(legion, file.path(out_dir, "validation_legionellaceae.csv"))
write_csv(dbrda, file.path(out_dir, "validation_dbrda_pooled.csv"))
saveRDS(list(asv = asv, asv_tax = asv_tax, asv97 = c97), "data/derived/dada2/asv_tables.rds")
print(size); print(comp, n = Inf); print(head(class_cmp, 12)); print(legion)
print(dbrda |> select(-r2adj_model) |> pivot_wider(names_from = table, values_from = c(F, p)), n = Inf)
