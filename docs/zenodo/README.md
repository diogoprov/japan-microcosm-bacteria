# Data and code for: Resource, prey and disturbance structure bacterial metacommunities in protist microcosm landscapes

- **Version:** {{VERSION}} ({{DATE}})
- **Authors:** Diogo B. Provete (ORCID 0000-0002-0097-0651), Catalina Cuellar-Gempeler (0000-0002-2634-9599), Kayoko Fukumori (0000-0002-3123-9335), Masanobu Kawachi (0000-0001-9911-0688), Silke Langenheder (0000-0002-5245-9935), Jasper Leavitt (0000-0003-3147-026X), Omneya Ahmed Osman (0000-0002-1289-5070), Noriko Takamura, and Mathew A. Leibold (0000-0003-3954-3187) [TO CONFIRM: order of the middle authors]
- **Contact:** Diogo B. Provete, Universidade Federal de Mato Grosso do Sul, Brazil (dbprovete@gmail.com)
- **Associated article:** [TO CONFIRM: authors, year, title, journal, DOI]
- **Raw sequence data:** European Nucleotide Archive, study PRJEB132693
- **Licence:** data under CC BY 4.0; code under the MIT licence

## Overview

This package contains the data, code and results behind the article above.
The experiment, described by Livingston et al. (2017, *Journal of Animal
Ecology* 86: 501–510, doi:10.1111/1365-2656.12639), consisted of four
experimental landscapes of protist microcosms (10 × 10 lattices of dishes
connected by dispersal), two of them periodically disturbed, in which the
resource (a wheat seed) and the protist predator *Didinium* and its prey
*Paramecium* and *Colpidium* were manipulated (Japan, 2013). After six
weeks, the bacterial community of each dish was sampled, and the V3–V4
region of the 16S rRNA gene was sequenced (Illumina MiSeq, 2 × 300 bp).
The reads were denoised into amplicon sequence variants (ASVs), and the
occurrence of the ASVs was analysed with a joint species distribution model
(Hmsc) that includes the phylogeny of the ASVs and the sequencing depth of
each dish, together with variation partitioning, distance-based redundancy
analysis, cross-validation of spatial terms, a decomposition of the predator
effect into direct and prey-mediated paths, and local contributions to beta
diversity.

Everything in the manuscript, the Supplementary Information and the
analysis report can be regenerated from the files here, except the two
first steps of the workflow, which need the raw reads (European Nucleotide
Archive) and the original experiment spreadsheets (not distributed; their
processed content is in `data/csv/patches.csv`).

## Contents

{{TREE}}

## Data files

All tables are comma-separated, UTF-8, with empty cells for missing values.

### `data/csv/patches.csv`: the 400 patches of the experiment

One row per patch (dish). Protist counts are those recorded in the 2013
experiment [TO CONFIRM: counting method and units, e.g. individuals per
sample volume].

| Column | Description |
|---|---|
| `patch_id` | Patch identifier: landscape and lattice position (`<disturbance>_<landscape>_<x>_<y>`) |
| `disturbance` | Disturbance regime: `No` (undisturbed) or `High` (periodically disturbed) |
| `landscape` | Landscape replicate within regime (2 or 3) |
| `x`, `y` | Position in the 10 × 10 lattice (1–10) |
| `sample` | 16S sample label (links to the rows of `asv_counts.csv`); empty if not sequenced |
| `sequenced` | Whether a 16S library was sequenced for the patch |
| `reads_asv` | Number of curated bacterial reads (sum over ASVs) |
| `in_analysis` | Whether the patch was analysed (at least 2,000 reads; 292 patches) |
| `resource`, `seed` | Resource treatment: patch with a wheat seed (`seed`, TRUE) or without |
| `inoc_sp_code` | Ciliate inoculated with its stock-culture bacteria: 1 = *Paramecium*, 2 = *Colpidium*, 3 = none |
| `didinium_inoculated` | Whether *Didinium* was inoculated (week 2) |
| `n_disturbances` | Number of disturbance events experienced (weeks 2–5; disturbed landscapes) |
| `patch_age` | Weeks since the patch was added to the landscape after a disturbance (6 in undisturbed landscapes) |
| `para_w2`–`para_w6` | *Paramecium* count in weeks 2–6 |
| `colp_w2`–`colp_w6` | *Colpidium* count in weeks 2–6 |
| `didi_w3`–`didi_w6`, `cyst_w3`–`cyst_w6` | *Didinium* active cells and cysts, weeks 3–6 |
| `paramecium`, `colpidium` | Week-6 counts used in the analyses (equal to `para_w6`, `colp_w6`) |
| `didinium_est_w3`–`didinium_est_w6` | *Didinium* established in the patch by that week (observed at least once, active or cyst, and not reset by a later disturbance) |
| `didinium_jae` | *Didinium* presence used by Livingston et al. (2017) and in the models (equal to `didinium_est_w6`) |
| `didinium_w5`, `didinium_w6`, `didinium_ever` | *Didinium* (active or cyst) observed in week 5, week 6, or in any week |
| `chla_w6` | Chlorophyll fluorescence in week 6 [TO CONFIRM: units] |
| `pilot_2014` | Whole sample used in a 2014 pilot extraction and not in the main run |

### `data/csv/asv_counts.csv`

Read counts of each ASV (columns) in each sequenced sample (rows; column
`sample`), after denoising, chimera removal and removal of chloroplasts,
mitochondria and sequences unclassified at kingdom level.

### `data/csv/asv_taxonomy.csv` and `data/csv/asv_sequences.fasta`

Taxonomy of each ASV (SILVA 138.2; Kingdom to Species, empty where
unassigned), the cluster it belongs to at 97% identity (`cluster_97`;
DECIPHER), and its sequence (also in FASTA).

### `data/csv/modelled_asvs.csv`

The ASVs included in the occurrence model (present in 10–90% of the analysed
patches; 339 ASVs) and in the abundance model (150 most abundant).

### `data/trees/`

Maximum-likelihood tree of the modelled ASVs (IQ-TREE 3; branch lengths in
substitutions per site), its ultrametric version used in the occurrence model
(`ape::chronos`), and a tree built from the taxonomy (sensitivity check).

### `data/derived/`

The same information as R objects, as read by the scripts:
`phase1_inputs_asv.rds` (response matrices, predictors, spatial
eigenvectors and cross-validation folds), `dada2/asv_tables.rds`,
`dada2/phylo_C.rds` (trees and phylogenetic correlation matrices),
`spatial_lattice.rds`, `samples.csv` and `patches_all400.csv`, plus the
alignment and IQ-TREE output (`dada2/phylogeny/`, `dada2/legionellaceae/`).

## Predictors of the occurrence model

Built by `analysis/04_prepare_phase1.R` from `patches.csv`: landscape
(four levels), seed (0/1), *Didinium* (`didinium_jae`, 0/1), *Paramecium*
and *Colpidium* (log(1 + week-6 count), standardised), edge (patch with fewer
than four neighbours in the lattice), and log sequencing depth (log of the
number of reads of the patch, because presence is recorded from the reads).

## Software

R 4.6.1 with the package versions in `environment/R_packages.csv` (full
session information in `environment/R_sessionInfo.txt`); external software
in `environment/external_software.csv` (cutadapt 5.2, IQ-TREE 3.1.4, BLAST+
2.17, Quarto). The main occurrence model was fitted with Hmsc-HPC (Rahman et
al. 2024, *PLOS Computational Biology* 20: e1011914,
doi:10.1371/journal.pcbi.1011914) in Python 3.12 (packages in
`environment/python_requirements.txt`; the `hmsc` package was installed from
github.com/hmsc-r/hmsc-hpc without its CUDA dependency) together with the
development version of Hmsc-R (3.4-1, github.com/hmsc-r/HMSC), installed in a
separate library; all post-processing used Hmsc 3.3.7 from CRAN.

## How to reproduce the analyses

Run the scripts from the package root in the order of
`analysis/00_workflow.sh`, which lists every command with the arguments used
and indicative run times. In brief:

| Step | Scripts | What it does |
|---|---|---|
| 1 | `01`, `03` | Patch metadata and spatial eigenvectors (needs the original spreadsheets; outputs provided) |
| 2 | `30`, `31` | DADA2 processing of the raw reads and ASV tables (needs the reads from the ENA: `30_dada2.R fetch <accession>`; outputs provided) |
| 3 | `04`, `32`, `45`, `33`, `37` | Model inputs, phylogeny, BLAST identification, tree figures |
| 4 | `42`, `43`, `26`, `10`, `11`, `19`, `28`, `36` | Main occurrence model (Hmsc-HPC, about 2 h 20 min), posterior modes, diagnostics, variance partitioning, predator effect through prey |
| 5 | `42`, `43`, `14`, `28`, `38`, `20` | Models without sequencing depth or phylogeny, Pagel's λ, check of the total predator effect |
| 6 | `13`, `27`, `12`, `18` | Models with explicit spatial eigenvectors and cross-validation |
| 7 | `06`, `22`, `29`, `39`, `44`, `40` | db-RDA, inoculum legacy, LCBD, count-model check |
| 8 | `21`, `manuscript/` | Report, manuscript and supplement (Quarto) |

The fitted main occurrence model is included
(`output/models/hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12_phyloml_depth_asv.rds`,
Hmsc 3.3.7 object), so steps 4–8 can start from it; all other model objects
are regenerated by the scripts.

Scripts not listed in `00_workflow.sh` (`05`, `07`, `08`, `09`, `15`, `16`,
`17`, `23`, `24`, `25`, `41`) document exploratory or superseded analyses
(an earlier joint species distribution model, single-level Hmsc models,
leave-one-out approximations, site-level variance shares and a
computing-time benchmark); `02` is the quality-control report of the
original data, and `34`–`35` prepare the submission of the raw reads to the
European Nucleotide Archive.

## Results

`output/phase1/` holds the result tables read by the manuscript and report
(Hmsc summaries per posterior mode in `hmsc/`, other analyses in
`extras_asv/`, sequence processing and BLAST in `dada2/`);
`output/figures/` the figures; `output/manuscript/` the manuscript and
supplement as rendered; `output/21_phase1_report.html` the analysis report.

## Use of generative AI

Generative AI (Claude, Anthropic) was used in writing code and text, under
the authors' supervision; see the AI disclosure statement of the article and
`docs/ai_interaction_log.md`.
