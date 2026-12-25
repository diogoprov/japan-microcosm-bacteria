# Sun Dec 20 00:55:00 2026 ------------------------------
# Deposit the data and code package on Zenodo with zen4R, as an UNPUBLISHED draft.
#
# Purpose: create (or resume) a Zenodo draft record with the metadata of the
#   study, reserve its DOI, and upload (i) the data and code package built by
#   analysis/46_zenodo_package.R and (ii) the snapshot of the GitHub release
#   (source tarball of a tag of diogoprov/japan-microcosm-bacteria, downloaded
#   with the GitHub CLI, so it works while the repository is private).
#   The record is NEVER published here: publish it by hand on the Zenodo web
#   page after the paper is accepted and all co-authors agree.
# Inputs:
#   output/zenodo/japan-microcosm-bacteria_<version>.zip  (analysis/46)
#   a tag <github_tag> already pushed to GitHub
#   Zenodo personal token in an environment variable (never in this file):
#     sandbox:  ZENODO_SANDBOX_TOKEN  (token from https://sandbox.zenodo.org)
#     real:     ZENODO_TOKEN          (token from https://zenodo.org)
# Outputs:
#   the Zenodo draft (record id and reserved DOI printed to the console)
#   output/zenodo/zenodo_<sandbox|zenodo>_record.csv: id, DOI and URL of the
#     draft, read on the next run to resume instead of creating a duplicate
#   output/zenodo/<repo>-<tag>.tar.gz: the GitHub snapshot that was uploaded
#   output/models/49_zenodo.log: run log
# Usage (from the project root):
#   export ZENODO_SANDBOX_TOKEN=...   # in the terminal, not in a file
#   Rscript analysis/49_zenodo_deposit.R
# Fields marked TO CONFIRM must be checked with the co-authors before the deposit
# on the real Zenodo (sandbox = FALSE).

suppressPackageStartupMessages({
  library(tidyverse)
  library(zen4R)
})

# ⚙️ Settings ----
# ==============================================================================
sandbox <- TRUE                      # TRUE: sandbox.zenodo.org (test, nothing archived); FALSE: zenodo.org
version <- "v1.0"                    # package version, as built by analysis/46
github_repo <- "diogoprov/japan-microcosm-bacteria"
github_tag <- "v1.0"                 # tag of the release to snapshot (must exist on GitHub)
ena_study <- "PRJEB132693"           # ENA study accession, registered by DBP on 2026-12-20 (private until release)
resume <- TRUE                       # TRUE: reuse the draft listed in the record file; FALSE: always create a new draft
licence <- "cc-by-4.0"               # CC BY 4.0, decided by DBP on 2026-12-20 (code under MIT is stated in the README)

ts_log <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande"), " ", ...)
  message(msg)
  cat(msg, "\n", file = log_file, append = TRUE)
}

# 📁 Paths ----
# ==============================================================================
setwd(here::here())
env <- if (sandbox) "sandbox" else "zenodo"
pkg_zip <- file.path("output/zenodo", paste0("japan-microcosm-bacteria_", version, ".zip"))
gh_tar <- file.path("output/zenodo", sprintf("%s-%s.tar.gz", basename(github_repo), github_tag))
record_file <- file.path("output/zenodo", sprintf("zenodo_%s_record.csv", env))
log_file <- "output/models/49_zenodo.log"
dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)

# 1. Checks before touching Zenodo ----
# ==============================================================================
token_var <- if (sandbox) "ZENODO_SANDBOX_TOKEN" else "ZENODO_TOKEN"
token <- Sys.getenv(token_var)
if (!nzchar(token)) stop("🔑 Set ", token_var, " in the terminal before running (see header).")
if (!file.exists(pkg_zip)) stop("📦 ", pkg_zip, " not found: run analysis/46_zenodo_package.R ", version, " first.")
# The package must be rebuilt after the last analysis; warn if it is older than the newest script.
newest_script <- max(file.mtime(list.files("analysis", "\\.(R|sh|qmd)$", full.names = TRUE)))
if (file.mtime(pkg_zip) < newest_script)
  warning("⚠️ ", pkg_zip, " is older than the newest script in analysis/: rebuild it with analysis/46.")
ts_log("🚀 Zenodo deposit (", env, "), package ", pkg_zip, sprintf(" (%.0f MB)", file.size(pkg_zip) / 1e6))

# 2. Snapshot of the GitHub release ----
# ==============================================================================
# The tarball is downloaded through the authenticated GitHub CLI, so the private
# repository needs no token here. It is what GitHub serves for the tag, i.e.
# exactly the committed files: data/raw/, slides/photos/ and the co-author drafts
# are gitignored and therefore never in it.
tag_ok <- system2("gh", c("api", sprintf("repos/%s/git/ref/tags/%s", github_repo, github_tag)),
                  stdout = FALSE, stderr = FALSE) == 0
if (!tag_ok) stop("🏷️ Tag ", github_tag, " not found on GitHub: create and push it first (git tag ", github_tag,
                  "; git push origin ", github_tag, ").")
if (!file.exists(gh_tar)) {
  tmp <- paste0(gh_tar, ".part")       # atomic write: never upload a half-downloaded file
  status <- system2("gh", c("api", sprintf("repos/%s/tarball/%s", github_repo, github_tag)), stdout = tmp)
  if (status != 0) stop("GitHub download failed")
  file.rename(tmp, gh_tar)
}
ts_log("🏷️ GitHub snapshot ", gh_tar, sprintf(" (%.1f MB)", file.size(gh_tar) / 1e6))

# 3. Metadata ----
# ==============================================================================
zen <- ZenodoManager$new(token = token, sandbox = sandbox)

rec <- NULL
if (resume && file.exists(record_file)) {
  prev <- read_csv(record_file, show_col_types = FALSE)
  rec <- zen$getDepositionById(prev$id[nrow(prev)])
  if (is.null(rec) || isTRUE(rec$is_published)) {
    ts_log("⚠️ Record ", prev$id[nrow(prev)], " not found as a draft; creating a new one.")
    rec <- NULL
  } else {
    ts_log("♻️ Resuming draft ", rec$id)
  }
}
if (is.null(rec)) rec <- ZenodoRecord$new()

rec$setResourceType("dataset")
rec$setTitle(paste("Data and code for: bacterial communities in experimental protist",
                   "metacommunities with a top predator (16S rRNA amplicons)"))  # TO CONFIRM: final paper title
rec$setDescription(paste(
  "<p>Data and code to reproduce the analyses of the bacterial 16S rRNA amplicon sequences from",
  "the protist microcosm experiment of Livingston et al. (2017, Journal of Animal Ecology 86: 501&ndash;510):",
  "two disturbance levels &times; two replicate landscapes of 10 &times; 10 patches, sampled in week 6.</p>",
  "<p>Contents: (i) <code>japan-microcosm-bacteria_", version, ".zip</code>, the patch metadata, ASV table,",
  "taxonomy, sequences and phylogenetic tree in open formats (CSV, FASTA, Newick), the R objects read by",
  "the scripts, all scripts and functions, result tables and figures, and the software versions",
  "(see README.html inside); (ii) <code>", basename(gh_tar), "</code>, the snapshot of the GitHub",
  "repository at release ", github_tag, ". The raw reads are in the European Nucleotide Archive",
  if (is.na(ena_study)) " [ENA accession to be added]" else paste0(" (", ena_study, ")"),
  ". Data under CC BY 4.0; code under the MIT licence.</p>", sep = " "))
rec$setVersion(version)
rec$setPublisher("Zenodo")
rec$addLanguage("eng")
rec$setKeywords(c("16S rRNA", "amplicon sequence variants", "metacommunity", "trophic cascade",
                  "protist microcosm", "joint species distribution model", "Hmsc"))
rec$setLicense(licence, sandbox = sandbox)

# Authors as in the manuscript draft of 2026-12-19 (order of the middle authors still to be decided).
# ORCIDs given by DBP on 2026-12-20 (check digits verified); Kawachi's added on 2026-12-24; Takamura has none listed (NA).
authors <- tribble(
  ~firstname,   ~lastname,               ~affiliation,                                         ~orcid,
  "Diogo B.",   "Provete",               "Universidade Federal de Mato Grosso do Sul",                          "0000-0002-0097-0651",
  "Catalina",   "Cuellar-Gempeler",      "California State Polytechnic University, Humboldt",                   "0000-0002-2634-9599",
  "Kayoko",     "Fukumori",              "National Institute for Environmental Studies",                        "0000-0002-3123-9335",
  "Masanobu",   "Kawachi",               "Biodiversity Division, National Institute for Environmental Studies", "0000-0001-9911-0688",
  "Silke",      "Langenheder",           "Uppsala University",                                                  "0000-0002-5245-9935",
  "Jasper",     "Leavitt",               "California State Polytechnic University, Humboldt",                   "0000-0003-3147-026X",
  "Omneya Ahmed", "Osman",                "IVL Swedish Environmental Research Institute",                        "0000-0002-1289-5070",
  "Noriko",     "Takamura",              "National Institute for Environmental Studies",                        NA_character_,
  "Mathew A.",  "Leibold",               "University of Florida",                                               "0000-0003-3954-3187"
)
rec$metadata$creators <- NULL   # rebuild the list on every run, so a resumed draft is not duplicated
for (i in seq_len(nrow(authors))) {
  rec$addCreator(firstname = authors$firstname[i], lastname = authors$lastname[i],
                 affiliations = authors$affiliation[i],
                 orcid = if (is.na(authors$orcid[i])) NULL else authors$orcid[i],
                 sandbox = sandbox)
}

rec$metadata$related_identifiers <- NULL
rec$addRelatedIdentifier(identifier = sprintf("https://github.com/%s/tree/%s", github_repo, github_tag),
                         scheme = "url", relation_type = "issupplementto")
if (!is.na(ena_study))
  rec$addRelatedIdentifier(identifier = paste0("https://www.ebi.ac.uk/ena/browser/view/", ena_study),
                           scheme = "url", relation_type = "isderivedfrom")
rec$addRelatedIdentifier(identifier = "10.1111/1365-2656.12639", scheme = "doi",
                         relation_type = "isderivedfrom")   # Livingston et al. 2017, the experiment

# 4. Draft, reserved DOI and files (never published here) ----
# ==============================================================================
rec <- zen$depositRecord(rec, reserveDOI = TRUE, publish = FALSE)
if (is.null(rec$id)) stop("Zenodo did not return a record: see the messages above.")
doi <- rec$getDOI()
ts_log("📝 Draft ", rec$id, ", reserved DOI ", doi)
write_csv(tibble(time = format(Sys.time(), tz = "America/Campo_Grande"), env = env, id = rec$id,
                 doi = doi, url = rec$links$self_html %||% NA_character_),
          record_file, append = file.exists(record_file))

# Upload only the files the draft does not have yet, so a rerun after a failed
# upload does not duplicate the ones that finished.
present <- vapply(zen$getFiles(rec$id)$entries %||% list(), \(f) f$key, character(1))
for (f in c(pkg_zip, gh_tar)) {
  if (basename(f) %in% present) {
    ts_log("⏭️ Already uploaded: ", basename(f))
    next
  }
  ts_log("⬆️ Uploading ", basename(f), sprintf(" (%.0f MB)", file.size(f) / 1e6))
  zen$uploadFile(f, record = rec)
}
ts_log("✅ Done. Review the draft at ", rec$links$self_html %||% "the Zenodo upload page",
       ". It stays unpublished until you publish it by hand.")
