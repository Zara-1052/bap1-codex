# 33_compartments/section_33g3_trans_profiles.R
# Which independent partner profiles can we compare across libraries?
# Unit  one 100 kb reference bin, with all twelve Hi-C samples aligned
# Inputs  33g2 scores, 33b switch parents, 33g1 map identities
# Outputs  33_compartments/tables/trans/{replicates,pure_early,original}.rds,
#          trans_support.tsv and trans_original.tsv
# Working directory  research/R. Rscript 33_compartments/section_33g3_trans_profiles.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/trajectory_measures.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
folder <- file.path(out, "trans")
sources <- fread(file.path(out, "trans_sources.tsv"))
parents <- fread(file.path(out, "original_loci_check.tsv.gz"))
keys <- c("chrom", "b100")
stopifnot(!anyDuplicated(parents, by = keys))

# 33g3.1  Restrict historical merged profiles to the displayed 816 parents
# Use only the coordinates here. Verification compares both columns
# against the earlier Figure 4I and checks the resulting subtraction.
load_counts <- function(panel, id) {
    path <- file.path(folder, paste0(panel, "_", id, ".rds"))
    x <- readRDS(path)
    stopifnot(x$summary$id == id, x$summary$panel == panel,
              x$summary$sha256 == sources$sha256[match(id, sources$id)],
              !anyDuplicated(x$scores, by = keys), nrow(x$scores) == x$summary$valid)
    x
}
control <- load_counts("original", "ctrl")
mutant <- load_counts("original", "mut")
original <- parents[, ..keys]
original[, transA_WT := control$scores[original, on = keys, balanced_A]]
original[, transA_KO := mutant$scores[original, on = keys, balanced_A]]
original[, dTransA_KO := transA_KO - transA_WT]
stopifnot(!anyNA(original))
print(original[1:4])
write_precise(original, file.path(out, "trans_original.tsv"))
saveRDS(original, file.path(folder, "original.rds"))

# 33g3.2  Restrict all libraries to their exact shared bin keys ------------
# For the P12-only reference the initial mask did not require an adult
# measurement. Keep any bins excluded at this later join with their IDs.
assemble <- function(panel) {
    profiles <- lapply(pc_fields, function(id) load_counts(panel, id))
    union <- unique(rbindlist(lapply(profiles, function(p) p$scores[, ..keys])))
    result <- copy(union)
    support <- list()
    for (i in seq_along(profiles)) {
        x <- copy(profiles[[i]]$scores)
        if (panel == "early") {
            x <- x[, .(chrom, b100, raw_early_ac = raw_AoverB,
                       raw_coding_tss = raw_activeoverdepleted, balanced_early_ac = balanced_AoverB,
                       balanced_coding_tss = balanced_activeoverdepleted)]
        }
        fields <- setdiff(names(x), keys)
        names_here <- paste(pc_fields[i], fields, sep = "_")
        lookup <- x[union, on = keys, which = TRUE]
        result[, (names_here) := x[lookup, ..fields]]
        support[[i]] <- cbind(profiles[[i]]$summary, missing = sum(is.na(lookup)))
    }
    valid <- complete.cases(result)
    cat(panel, nrow(result), "in union,", sum(valid), "in all maps\n")
    list(common = result[valid], incomplete = result[!valid], summary = rbindlist(support))
}
joint <- assemble("stable")
early <- assemble("early")
saveRDS(joint$common, file.path(folder, "replicates.rds"))
saveRDS(early$common, file.path(folder, "pure_early.rds"))
saveRDS(list(stable = joint$incomplete, early = early$incomplete), file.path(folder, "unpaired.rds"))
support <- rbindlist(list(control$summary, mutant$summary, joint$summary, early$summary), fill = TRUE)
write_precise(support, file.path(out, "trans_support.tsv"))
cat("Saved profiles and unmatched records to", folder, "\n")
