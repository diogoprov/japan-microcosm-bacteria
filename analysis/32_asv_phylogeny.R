# Thu Oct 22 09:52:06 2026 ------------------------------
# Phase 1b: phylogeny of the modelled ASVs, for the phylogenetic Hmsc variant --
# (docs/phase1_plan.md section 52). ASVs in the occurrence (Y_pa) or abundance
# (Y_ab) responses of the ASV inputs are aligned with DECIPHER, and a
# maximum-likelihood tree is inferred with IQ-TREE (ModelFinder, 1000
# ultrafast bootstrap replicates). The tree is rooted at the midpoint and made
# ultrametric (penalised likelihood, ape::chronos), as the Brownian correlation
# matrix used by Hmsc assumes. A taxonomy tree (phylum to genus) is the
# robustness check for phylogenetic uncertainty.
# Usage: PHASE1_DATA=asv Rscript analysis/32_asv_phylogeny.R [threads]
# Outputs: data/derived/dada2/phylogeny/ (alignment, IQ-TREE files) and
#          data/derived/dada2/phylo_C.rds (correlation matrices, both trees).

suppressPackageStartupMessages({
  library(tidyverse)
  library(DECIPHER)
  library(ape)
})
source("R/functions.R")
args <- commandArgs(trailingOnly = TRUE)
threads <- if (length(args) >= 1) args[1] else "AUTO"
set.seed(20261022)
stopifnot(phase1_source() == "asv")
dir <- "data/derived/dada2/phylogeny"
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

d <- readRDS(phase1_inputs_file())
asv_tax <- readRDS("data/derived/dada2/asv_tables.rds")$asv_tax
ids <- union(colnames(d$Y_pa), colnames(d$Y_ab))
tx <- asv_tax[match(ids, asv_tax$asv), ]
seqs <- Biostrings::DNAStringSet(setNames(tx$seq, tx$asv))

# 1. Alignment.
aln <- AlignSeqs(seqs, processors = NULL, verbose = FALSE)
Biostrings::writeXStringSet(aln, file.path(dir, "asv_aln.fasta"))

# 2. Maximum-likelihood tree (IQ-TREE; model chosen by ModelFinder).
prefix <- file.path(dir, "asv_iqtree")
status <- system2("iqtree3", c("-s", file.path(dir, "asv_aln.fasta"), "-m", "MFP", "-B", "1000",
                               "-T", threads, "--seed", "20261022", "--prefix", prefix, "-redo", "--quiet"))
stopifnot(status == 0)
ml <- read.tree(paste0(prefix, ".treefile"))
ml_root <- phangorn::midpoint(ml)
ml_ultra <- chronos(ml_root, lambda = 1, quiet = TRUE)
class(ml_ultra) <- "phylo"

# 3. Taxonomy tree (unresolved levels get the label of the level above).
tt <- tx |>
  transmute(asv, Phylum, Class, Order, Family, Genus) |>
  mutate(across(Phylum:Genus, \(x) x)) |>
  mutate(Phylum = coalesce(Phylum, "p_unknown"),
         Class = paste0(Phylum, "|", coalesce(Class, "c_unknown")),
         Order = paste0(Class, "|", coalesce(Order, "o_unknown")),
         Family = paste0(Order, "|", coalesce(Family, "f_unknown")),
         Genus = paste0(Family, "|", coalesce(Genus, "g_unknown"))) |>
  mutate(across(everything(), factor)) |>
  as.data.frame()
tax_tree <- as.phylo(~Phylum / Class / Order / Family / Genus / asv, data = tt, collapse = FALSE)
tax_tree <- compute.brlen(tax_tree, method = "Grafen")
tax_tree <- multi2di(tax_tree, random = FALSE)
tax_tree$edge.length[tax_tree$edge.length == 0] <- 1e-6

C_of <- \(tr) vcv(tr, corr = TRUE)[ids, ids]
model_line <- grep("Best-fit model", readLines(paste0(prefix, ".iqtree")), value = TRUE)
saveRDS(list(ml = ml_ultra, ml_raw = ml, taxonomy = tax_tree,
             C_ml = C_of(ml_ultra), C_tax = C_of(tax_tree), model = model_line),
        "data/derived/dada2/phylo_C.rds")
message(length(ids), " ASVs; ", model_line)
