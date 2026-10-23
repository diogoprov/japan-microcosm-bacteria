#!/bin/zsh
# Fri Oct 23 2026 ------------------------------
# Full analysis workflow, in the order and with the arguments used for the
# results in the manuscript, the Supplementary Information and the report.
# Each step can be run on its own from the project root. Times are those on a
# 2026 laptop (Apple M5 Pro, 18 cores) and are indicative only.
# Steps 1-2 need files that are not distributed (raw FASTQ: European
# Nucleotide Archive; experiment spreadsheets of the co-authors); their
# outputs are distributed in data/derived/, so the workflow can be resumed
# at step 3. Model objects are not distributed except the main occurrence
# model; the other steps regenerate them.
set -e
cd "$(dirname "$0")/.."
export PHASE1_DATA=asv OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
step() { echo "\n== $1 ($(date))"; }

# 1. Patch metadata and lattice (needs data/raw/) ------------------------------
step "1 curation"
Rscript analysis/01_curation.R            # data/derived/patches_all400.csv, samples.csv
Rscript analysis/03_spatial.R             # data/derived/spatial_lattice.rds (MEMs)

# 2. Sequence processing (needs the raw FASTQ; see analysis/30_dada2.R fetch) --
step "2 DADA2"
Rscript analysis/30_dada2.R prep 4        # cutadapt primer removal
Rscript analysis/30_dada2.R run 260 190 16  # DADA2 (~25 min with 16 cores)
Rscript analysis/31_asv_vs_otu.R          # ASV tables (data/derived/dada2/asv_tables.rds)
                                          # and 97% clustering; the OTU comparison needs
                                          # the original OTU table (not distributed)

# 3. Model inputs, phylogeny and identification ---------------------------------
step "3 inputs and phylogeny"
Rscript analysis/04_prepare_phase1.R      # data/derived/phase1_inputs_asv.rds
Rscript analysis/32_asv_phylogeny.R 8     # DECIPHER alignment, IQ-TREE 3 ML tree, C matrices
zsh analysis/45_blast_local.sh            # closest described species (Table S6)
Rscript analysis/33_asv_tree_figures.R    # Figures S1-S2
Rscript analysis/37_legionellaceae_tree.R # Legionellaceae placement tree (main text)

# 4. Main occurrence model: phylogeny + sequencing depth, Hmsc-HPC (~2 h 20 min)
# Python environment: environment/python_requirements.txt (Python 3.12);
# development Hmsc-R 3.4-1 in a separate library (see analysis/41).
step "4 main Hmsc model"
Rscript analysis/42_hmsc_hpc_phylo.R export depth
D=output/models/hmsc_hpc_phylo_depth
for b in 0 1 2 3; do
  TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1 ~/.venvs/hmsc-hpc/bin/python -m hmsc.run_gibbs_sampler \
    --input $D/init.rds --output $D/post_batch$b.rds --samples 250 --transient 2500 --thin 100 \
    --chains $((4*b)) $((4*b+1)) $((4*b+2)) $((4*b+3)) --rngseed $((3026+b)) --fp 64 --verbose 2500 &
done; wait
Rscript analysis/43_phylo_model_import.R depth   # into Hmsc 3.3.7 (CRAN)
stub=hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_phyloml_depth_asv
Rscript analysis/26_hmsc_modes.R $stub           # posterior modes
for f in output/models/${stub}_mode*.rds; do
  s=$(basename $f .rds)
  [ $(Rscript -e "cat(length(readRDS('$f')\$postList))") -ge 2 ] && Rscript analysis/10_hmsc_diagnostics.R $f
  Rscript analysis/11_hmsc_vp_split.R $f && Rscript analysis/19_hmsc_internal_structure.R $s
done
Rscript analysis/43_phylo_model_import.R depth   # rho by mode
Rscript analysis/28_cascade_paths.R 4 main       # predator effect through prey
Rscript analysis/36_asv_tree_trait_figures.R     # Figures S3-S4

# 5. Alternative occurrence models (Supplementary Information S7) ---------------
step "5 alternative models"
# Phylogeny without sequencing depth (Hmsc-HPC, ~2 h): as step 4 without "depth"
Rscript analysis/42_hmsc_hpc_phylo.R export
D=output/models/hmsc_hpc_phylo
for b in 0 1 2 3; do
  TF_NUM_INTRAOP_THREADS=4 TF_NUM_INTEROP_THREADS=1 ~/.venvs/hmsc-hpc/bin/python -m hmsc.run_gibbs_sampler \
    --input $D/init.rds --output $D/post_batch$b.rds --samples 250 --transient 2500 --thin 100 \
    --chains $((4*b)) $((4*b+1)) $((4*b+2)) $((4*b+3)) --rngseed $((2026+b)) --fp 64 --verbose 2500 &
done; wait
Rscript analysis/42_hmsc_hpc_phylo.R import      # comparison with the model without phylogeny
Rscript analysis/43_phylo_model_import.R
Rscript analysis/28_cascade_paths.R 4 nodepth
# Neither phylogeny nor depth (Hmsc in R, 16 chains, ~25 min)
Rscript analysis/14_hmsc_two_levels.R 250 100 2500 16 fine 1 2
stub=hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_asv
Rscript analysis/26_hmsc_modes.R $stub
for f in output/models/${stub}_mode*.rds; do
  s=$(basename $f .rds)
  [ $(Rscript -e "cat(length(readRDS('$f')\$postList))") -ge 2 ] && Rscript analysis/10_hmsc_diagnostics.R $f
  Rscript analysis/11_hmsc_vp_split.R $f && Rscript analysis/19_hmsc_internal_structure.R $s
done
Rscript analysis/28_cascade_paths.R 4 nophylo
Rscript analysis/38_phylo_signal_betas.R          # Pagel's lambda per predictor (S8)
# Model without prey, for the check of the total Didinium effect
Rscript analysis/14_hmsc_two_levels.R 250 100 2500 6 fine 1 2 noprey
Rscript analysis/14_hmsc_two_levels.R 250 100 2500 4 fine 1 2
Rscript analysis/20_hmsc_cascade.R hmsc_m2_pa_2lev_s250_t100_tr2500_c6_fine_nf12_noprey_asv \
  hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12_asv

# 6. Explicit spatial predictors and cross-validation (models without phylogeny)
step "6 MEMs and cross-validation"
Rscript analysis/13_hmsc_alpha_sens.R S0
Rscript analysis/27_hmsc_mem.R pa 5 8; Rscript analysis/27_hmsc_mem.R ab 5 8
Rscript analysis/27_hmsc_mem.R pa 0 4; Rscript analysis/27_hmsc_mem.R ab 0 4
for stub in hmsc_mem5_pa_s250_t100_tr2500_c8_asv hmsc_mem5_ab_s250_t100_tr2500_c8_asv; do
  Rscript analysis/10_hmsc_diagnostics.R output/models/$stub.rds
  Rscript analysis/11_hmsc_vp_split.R output/models/$stub.rds
  Rscript analysis/19_hmsc_internal_structure.R $stub
done
for m in hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12_asv hmsc_m2_pa_alpha_S0_asv \
         hmsc_mem0_pa_s250_t100_tr2500_c4_asv hmsc_mem5_pa_s250_t100_tr2500_c8_asv \
         hmsc_mem0_ab_s250_t100_tr2500_c4_asv hmsc_mem5_ab_s250_t100_tr2500_c8_asv; do
  Rscript analysis/12_hmsc_cv.R output/models/$m.rds 4 block
  Rscript analysis/12_hmsc_cv.R output/models/$m.rds 4 random
done
for cv in cv4 cvr4; do
  Rscript analysis/18_hmsc_cv_compare.R --tag=mem_asv --cv=$cv hmsc_mem0_pa_s250_t100_tr2500_c4_asv \
    hmsc_mem5_pa_s250_t100_tr2500_c8_asv hmsc_m2_pa_alpha_S0_asv hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12_asv
  Rscript analysis/18_hmsc_cv_compare.R --tag=s0ref_asv --cv=$cv hmsc_m2_pa_alpha_S0_asv \
    hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12_asv
done

# 7. Community composition -------------------------------------------------------
step "7 composition"
Rscript analysis/11_hmsc_vp_split.R output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c4_fine_nf12_asv.rds
Rscript analysis/06_dbrda.R 2000 799              # db-RDA per landscape
Rscript analysis/22_phase1_extras.R               # pooled db-RDA, MSR, bacteria vs protists
Rscript analysis/29_dbrda_inoculum.R              # inoculum and total Didinium effect
Rscript analysis/39_lcbd_brms.R 4                 # LCBD and its regression
Rscript analysis/44_lcbd_correlogram.R            # Moran's I correlogram of LCBD
Rscript analysis/40_gllvm_nb.R 10 2               # count JSDM check (report only; ~1 h 40 min)

# 8. Documents --------------------------------------------------------------------
step "8 documents"
quarto render analysis/21_phase1_report.qmd --output-dir ../output
for q in phase1_draft phase1_supplement; do
  quarto render manuscript/$q.qmd --output-dir ../output/manuscript
  python3 manuscript/docx_line_page_numbers.py output/manuscript/$q.docx
done
step "done"
