# 01_measurements/section_01a_libraries.R
# Which cerebellar DNA observations can be compared at each age?
# Unit: one evoC library, prepared from a pool of mice.
# Inputs: P12 and adult DUET QC summary CSVs and their BigWig directories.
# Outputs: 01_measurements/tables/{evoc_samples,cpg_sources}.tsv, library_qc.rds.
# Working directory: research/R
# Rscript 01_measurements/section_01a_libraries.R

suppressPackageStartupMessages(library(dplyr))
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
p12 <- "early-modality/upstream"
adult <- "mariner_hi-c/biomodal/upstream/duet-1.5.0_evoC_Bap1_run_6bp"
tables <- "01_measurements/tables"
dir.create(tables, showWarnings = FALSE, recursive = TRUE)

# 1. Read each report in full. Some metadata fields are specific to one release.
# In particular, a missing batch 2 list of contributors is not a single animal.
read_report <- function(folder) {
  path <- list.files(file.path(repos, folder, "reports"), "Summary[.]csv$", full.names = TRUE)
  if (length(path) != 1) stop("Expected one QC report in ", folder, ". Found ", paste(path, collapse = ", "))
  read.csv(path, check.names = FALSE, na.strings = c("", "NA"),
           colClasses = c(mice_pooled = "character", original_sample_name = "character"))
}
p12_qc <- read_report(p12) %>% mutate(stage = "P12", pipeline_source = p12)
adult_qc <- read_report(adult) %>% mutate(stage = "adult", pipeline_source = adult)
libraries <- bind_rows(arrange(p12_qc, sample_id), arrange(adult_qc, sample_id))
duplicates <- libraries %>% count(sample_id) %>% filter(n != 1)
if (nrow(duplicates)) stop("Repeated library ", duplicates$sample_id[1])
balance <- xtabs(~ stage + condition + sex, data = libraries)
print(balance)
stopifnot(nrow(libraries) == 16L, all(balance == 2),
          setequal(libraries$condition, c("control", "mutant")))

# 2. Each library has two files from the same assay. The read denominator
# is shared. Distinct file names alone do not establish distinct libraries.
directory <- ifelse(libraries$stage == "P12", "bigwig", "bigwig/bigwig")
libraries <- libraries %>%
  mutate(mc = file.path(directory, "mc", paste0(sample_id, ".genome.mc_bedgraph.bw")),
         hmc = file.path(directory, "hmc", paste0(sample_id, ".genome.hmc_bedgraph.bw")))
paths <- file.path(repos, c(libraries$mc, libraries$hmc))
missing_files <- paths[!file.exists(paths)]
if (length(missing_files)) stop("Missing fraction track ", missing_files[1])
sources <- data.frame(path = paths, size = file.size(paths),
                      sha256 = vapply(paths, digest::digest, "", file = TRUE, algo = "sha256"))
if (anyDuplicated(sources$sha256)) stop("Duplicate track ", sources$path[anyDuplicated(sources$sha256)])
print(libraries %>% select(stage, sample_id, batch, condition, sex, mice_pooled))
data.table::fwrite(libraries, file.path(tables, "evoc_samples.tsv"), sep = "\t", na = "NA")
data.table::fwrite(sources, file.path(tables, "cpg_sources.tsv"), sep = "\t")
saveRDS(libraries, file.path(tables, "library_qc.rds"))
cat("Saved QC for", nrow(libraries), "pools and", nrow(sources), "distinct tracks in", tables, "\n")
