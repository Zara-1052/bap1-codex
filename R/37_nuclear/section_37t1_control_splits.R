# 37_nuclear/section_37t1_control_splits.R
# Can activity be matched in controls that will never enter the corresponding test?
# Unit  one plotted chromatin track with nominal and verified collection arm
# Inputs  02a assays, 20a public metadata and 24a0 track identities
# Outputs  37_nuclear/tables/temporal_split_{samples,correction}.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37t1_control_splits.R

suppressPackageStartupMessages(library(data.table))
source("37_nuclear/assay_design.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- as.data.table(nuclear_tracks())
selected <- tracks[mark %in% c("ac","ub","me3","atac") & stage %in% c("P12", "adult")]
public <- fread("20_fragments/tables/public_metadata.tsv", colClasses = c(collection_date = "character"))
identity <- fread("24_scale/tables/track_identity_chr19.tsv", colClasses = c(best_date = "character", assumed_date = "character"))
prefix <- c(ub = "H2AK119ubLate", ac = "H3K27acLate", me3 = "H3K27me3Late")

# 37t1.1  Restore the numbered-track assumption of the original split -------
# The early preparation split and the ATAC dates already have sample
# labels. Only the three adult ChIP families use the public name proxy.
metadata <- copy(selected)
metadata[, nominal_date := as.character(batch)]
histone <- which(metadata$stage == "adult" & metadata$mark != "atac")
nominal <- paste0(prefix[metadata$mark[histone]], ifelse(metadata$condition[histone] == "ctrl", "Ctrl", "Mut"),
                  metadata$replicate[histone])
metadata[histone, nominal_date := public$collection_date[match(nominal, public$public_name)]]
arm_from_date <- function(stage, mark, date) {
    ifelse(stage == "P12", date == "241206", ifelse(mark == "atac", date == "2025-07-31", startsWith(date, "2025")))
}
metadata[, arm := as.integer(arm_from_date(stage, mark, nominal_date))]
original <- metadata[, .(track, stage, mark, condition, batch, replicate, role, note, size, arm, nominal_date)]
print(original[, .N, by = .(stage, mark, arm, condition)])
balance <- dcast(original, stage + mark + arm ~ condition, value.var = "track", fun.aggregate = length)
stopifnot(!anyNA(original$arm), all(balance$ctrl == balance$mut), all(balance$ctrl >= 2L))
fwrite(original, file.path(out, "temporal_split_samples.tsv"), sep = "\t", na = "NA")

# 37t1.2  Does the later measured identity change a split? -----------------
# Four H3K27me3 plotting tracks had the wrong date under their nominal
# number. Recompute the split itself before allowing any later use.
match_id <- match(basename(metadata$path[histone]), identity$track)
stopifnot(!anyNA(match_id), all(identity$assumed_public[match_id] == nominal),
          all(identity$assumed_date[match_id] == original$nominal_date[histone]))
corrected <- original[histone]
corrected[, c("assumed_public", "best_public", "verified_date") :=
             .(nominal, identity$best_public[match_id], identity$best_date[match_id])]
corrected[, verified_arm := as.integer(arm_from_date(stage, mark, verified_date))]
print(corrected[nominal_date != verified_date, .(track, nominal_date, verified_date, arm, verified_arm)])
fwrite(corrected, file.path(out, "temporal_split_correction.tsv"), sep = "\t")
stopifnot(all(corrected$arm == corrected$verified_arm))
cat("The date correction changes", sum(corrected$arm != corrected$verified_arm), "arm assignments. Saved", out, "\n")
