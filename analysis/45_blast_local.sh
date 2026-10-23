#!/bin/zsh
# Fri Oct 23 15:19:30 2026 ------------------------------
# Phase 1b: closest described species of the dominant ASVs (local BLAST+) ----
# Query: the ten most abundant ASVs and all Legionellaceae ASVs (40
# sequences; Supplementary Information S5). Database: NCBI RefSeq 16S rRNA
# sequences of Bacteria (TargetedLoci), built locally with makeblastdb
# (BLAST database version 4, because the pre-formatted v5 database raised an
# LMDB error on macOS). The searches of 2026-10-22 used BLAST+ 2.17.
# An exploratory search on the NCBI web server (core_nt) is kept for the
# record in output/phase1/dada2/blast_core_nt_*.txt; it is not used in the
# manuscript.
# Usage: zsh analysis/45_blast_local.sh
# Output: output/phase1/dada2/blast_query.fasta, blast_16S_refseq_local.tsv
set -e
cd "$(dirname "$0")/.."
OUT=output/phase1/dada2
DB=data/reference/ncbi_16S
mkdir -p $DB $OUT

# 1. Query sequences.
Rscript -e '
a <- readRDS("data/derived/dada2/asv_tables.rds")
reads <- colSums(a$asv)
tax <- a$asv_tax
top10 <- names(sort(reads, decreasing = TRUE))[1:10]
q <- tax[tax$asv %in% union(top10, tax$asv[tax$Family %in% "Legionellaceae"]), ]
q <- q[order(-reads[q$asv]), ]
writeLines(paste0(">", q$asv, "\n", q$seq), "output/phase1/dada2/blast_query.fasta")
cat(nrow(q), "query sequences\n")'

# 2. Database (downloaded once).
if [ ! -f $DB/refseq16S.nsq ]; then
  (cd $DB && curl -sSO https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz &&
   gunzip -f bacteria.16SrRNA.fna.gz &&
   makeblastdb -in bacteria.16SrRNA.fna -dbtype nucl -out refseq16S -blastdb_version 4 -parse_seqids)
fi

# 3. Search: five best hits per query.
blastn -version | head -1
blastn -query $OUT/blast_query.fasta -db $DB/refseq16S \
  -outfmt "6 qseqid sacc pident length qlen evalue bitscore stitle" \
  -max_target_seqs 5 -num_threads 4 > $OUT/blast_16S_refseq_local.tsv
