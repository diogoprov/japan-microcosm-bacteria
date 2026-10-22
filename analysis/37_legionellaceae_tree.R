# Thu Oct 22 11:41:05 2026 ------------------------------
# Phase 1b: placement of the Legionellaceae ASVs among reference sequences -----
# The 32 Legionellaceae ASVs with the closest sequences found by BLAST (plan
# section 55): the Legionella-like strains from the testate amoeba Arcella
# (Gomaa et al. 2018), uncultured clones from fish-culture and drinking water,
# the nearest described species (NCBI RefSeq 16S), L. pneumophila and
# Fluoribacter dumoffii, with Coxiella burnetii (Legionellales) as outgroup.
# References are trimmed to the V3-V4 amplicon; ML tree with IQ-TREE
# (ModelFinder, 1000 ultrafast bootstraps).
# Usage: Rscript analysis/37_legionellaceae_tree.R
# Outputs: data/derived/dada2/legionellaceae/ and
#          output/figures/legionellaceae_tree.png

suppressPackageStartupMessages({
  library(tidyverse)
  library(Biostrings)
  library(DECIPHER)
  library(ape)
  library(ggtree)
})
set.seed(20261022)
dir <- "data/derived/dada2/legionellaceae"
dir.create(dir, recursive = TRUE, showWarnings = FALSE)

a <- readRDS("data/derived/dada2/asv_tables.rds")
tx <- a$asv_tax |> mutate(reads = colSums(a$asv)[asv]) |> filter(Family %in% "Legionellaceae")
asv <- DNAStringSet(setNames(tx$seq, tx$asv))

refs <- tribble(
  ~acc,          ~label,                                              ~source,
  "MG591768.1",  "Legionella sp. LLAB_8 (Arcella hemisphaerica)",     "genbank",
  "MG591758.1",  "Legionella sp. LLAB_41 (Arcella hemisphaerica)",    "genbank",
  "KF945130.1",  "uncultured clone B3H4 (fish broodstock water)",     "genbank",
  "HQ111731.1",  "uncultured Legionella TW-A83 (drinking water)",     "genbank",
  "AY924101.1",  "uncultured Legionella Sb1-5 (drinking water)",      "genbank",
  "NR_036803.1", "Legionella drozanskii LLAP1",                       "refseq",
  "NR_178918.1", "Legionella norrlandica LEGN",                       "refseq",
  "NR_044971.1", "Legionella worsleiensis NCTC 12377",                "refseq",
  "NR_117981.1", "Legionella steelei IMVS-3376",                      "refseq",
  "NR_178862.1", "Legionella indianapolisensis SMNF-IS",              "refseq",
  "NR_074231.1", "Legionella pneumophila Philadelphia 1",             "refseq",
  "NR_119025.1", "Fluoribacter dumoffii NY 23",                       "refseq",
  "NR_104916.1", "Coxiella burnetii ATCC VR-615 (outgroup)",          "refseq")

# Reference sequences: RefSeq 16S from the local NCBI file (analysis/30 notes,
# plan section 55); GenBank clones from NCBI E-utilities (accessions only).
rs <- readDNAStringSet("data/reference/ncbi_16S/bacteria.16SrRNA.fna")
names(rs) <- sub(" .*", "", names(rs))
gb_file <- file.path(dir, "genbank_refs.fasta")
if (!file.exists(gb_file))
  download.file(sprintf("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s&rettype=fasta&retmode=text",
                        paste(refs$acc[refs$source == "genbank"], collapse = ",")), gb_file, quiet = TRUE)
gb <- readDNAStringSet(gb_file); names(gb) <- sub(" .*", "", names(gb))
ref_seqs <- c(rs[refs$acc[refs$source == "refseq"]], gb[refs$acc[refs$source == "genbank"]])
stopifnot(length(ref_seqs) == nrow(refs))

# Align everything, then keep the columns spanned by the ASVs (V3-V4).
aln <- AlignSeqs(c(asv, ref_seqs), verbose = FALSE)
m <- as.matrix(aln)
cols <- which(colSums(m[names(asv), , drop = FALSE] != "-") > 0)
trimmed <- DNAStringSet(apply(m[, min(cols):max(cols)], 1, paste, collapse = ""))
writeXStringSet(trimmed, file.path(dir, "legionellaceae_aln.fasta"))

prefix <- file.path(dir, "legionellaceae_iqtree")
stopifnot(system2("iqtree3", c("-s", file.path(dir, "legionellaceae_aln.fasta"), "-m", "MFP", "-B", "1000",
                               "-o", "NR_104916.1", "--seed", "20261022", "--prefix", prefix,
                               "-redo", "--quiet")) == 0)
tr <- read.tree(paste0(prefix, ".treefile"))
tr <- root(tr, "NR_104916.1", resolve.root = TRUE)

tip <- tibble(label = tr$tip.label) |>
  left_join(transmute(tx, label = asv, reads, share = reads / sum(colSums(a$asv))), by = "label") |>
  left_join(transmute(refs, name = label, label = acc, source), by = "label") |>
  mutate(kind = if_else(is.na(source), "ASV (this study)", "reference"),
         text = if_else(kind == "reference", paste0(name, "  ", label),
                        if_else(share > 0.001, sprintf("%s (%.1f%% of reads)", label, 100 * share), label)))
g <- ggtree(tr, linewidth = 0.3) %<+% tip +
  geom_tippoint(aes(subset = kind == "ASV (this study)", size = share), colour = "#D55E00", alpha = 0.8) +
  geom_tippoint(aes(subset = kind == "reference"), shape = 17, size = 1.8, colour = "grey20") +
  geom_tiplab(aes(label = text, fontface = if_else(kind == "reference", "italic", "plain")),
              size = 2.4, offset = 0.004) +
  geom_nodelab(aes(subset = !isTip & suppressWarnings(as.numeric(label)) >= 70),
               size = 2, hjust = 1.2, vjust = -0.4, colour = "grey30") +
  geom_treescale(width = 0.02, fontsize = 2.6, linesize = 0.4, offset = 0.6) +
  scale_size_area(max_size = 5, breaks = c(0.001, 0.01, 0.1, 0.5), labels = c("0.1%", "1%", "10%", "50%"),
                  name = "Share of reads") +
  hexpand(0.45) +
  labs(caption = "Node labels: ultrafast bootstrap >= 70. Scale: substitutions per site. Root: Coxiella burnetii.") +
  theme(legend.position = "bottom")
ggsave("output/figures/legionellaceae_tree.png", g, width = 9, height = 10, dpi = 200, bg = "white")
message("Best-fit model: ", grep("Best-fit model", readLines(paste0(prefix, ".iqtree")), value = TRUE))
