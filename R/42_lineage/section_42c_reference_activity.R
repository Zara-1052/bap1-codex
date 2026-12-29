# 42_lineage/section_42c_reference_activity.R
# Are the marker elements most accessible in their assigned normal states?
# Unit: a marker set measured in one library and cell type.
# Inputs: 42a grouped counts and labels, 42b marker assignments.
# Outputs: 42_lineage/tables/gc_cpm.rds, chosen_libraries.tsv,
# external_activity.tsv.gz, external_marker_matrix.tsv.
# Working directory: research/R
# Rscript 42_lineage/section_42c_reference_activity.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "42_lineage/tables"
data.table::setDTthreads(2L)
counts <- readRDS(file.path(tables,"counts.rds"))
samples <- read.delim(file.path(tables,"samples.tsv"), quote = "")
sites <- readRDS(file.path(tables,"anchors.rds"))
early_states <- c("GCP_postnatal","GC_diff_P4P7","GC_mature_P4P7")
later_states <- c("GC_diff_P14","GC_mature_P14","GC_mature_P63")
postnatal <- c(early_states, later_states)
lineage <- c("GCP_prenatal","GC_diff_prenatal",postnatal)
stopifnot(identical(colnames(counts), samples$key_id), all(colSums(counts) == samples$access_counts),
          identical(rownames(counts)[sites$order + 1L], sites$peak))

# 1. There are two source libraries per age and state. The first three
# marker classes pool P4 and P7, giving four measured groups apiece.
expected <- data.frame(Dev_stage = c(rep(c("P04","P07"), each = 3), "P14","P14","P63"),
                       Cell_type = c(early_states, early_states, later_states))
chosen <- inner_join(expected, samples, by = c("Dev_stage","Cell_type"), relationship = "one-to-many")
stopifnot(nrow(chosen) == 2L * nrow(expected), all(chosen$n >= 50),
          all(count(chosen, Dev_stage, Cell_type, Sex)$n == 1),
          all(count(chosen, Dev_stage, Cell_type)$n == 2), setequal(chosen$Sex, c("F","M")))
print(select(chosen, key_id, Dev_stage, Sex, n, access_counts))
write_precise(chosen, file.path(tables, "chosen_libraries.tsv"))

# 2. Normalize by total accessibility over all peaks before restricting to
# autosomes or markers. Inspect the signal from the first mature P14 peak.
cpm <- sweep(counts[, chosen$key_id] * 1e6, 2, chosen$access_counts, "/")
stopifnot(max(abs(colSums(cpm) - 1e6)) < 1e-7)
gc_cpm <- data.frame(order = sites$order, cpm[sites$order + 1L, ], check.names = FALSE)
peak <- which(sites$primary & sites$ref_type == "GC_mature_P14")[1]
print(sites[peak,c("peak","primary","ref_type")])
print(t(gc_cpm[peak, ]))
saveRDS(gc_cpm, file.path(tables, "gc_cpm.rds"))

# 3. The same panel can be measured in other cell types and small subsets.
# Sum once per marker group, then divide by depth and the number of markers.
marker_profile <- function(state) {
  used <- which(sites$primary & sites$ref_type == state)
  signal <- colSums(counts[sites$order[used] + 1L, , drop = FALSE])
  samples %>% mutate(tag = state, loci = length(used), counts = unname(signal),
                     cpm_per_locus = counts * 1e6 / access_counts / loci)
}
activity <- bind_rows(lapply(lineage, marker_profile))
write_precise(activity, file.path(tables, "external_activity.tsv.gz"))

# 4. Each source group contributes equally, regardless of its cell count.
# The same atlas supplied the marker labels. Diagonal maxima check label
# interpretation and cannot establish independent biological replication.
display <- activity %>% filter(tag %in% postnatal, Cell_type %in% postnatal,
                              Dev_stage %in% c("P04","P07","P14","P63"), n >= 50)
stopifnot(setequal(display$key_id, chosen$key_id))
n <- table(display$tag, display$Cell_type)[postnatal,postnatal]
stopifnot(all(t(n) == c(4,4,4,2,2,2)))
average <- with(display, tapply(cpm_per_locus, list(tag,Cell_type), mean))[postnatal,postnatal]
print(round(average, 2))
stopifnot(all(max.col(average) == seq_along(postnatal)))
write_precise(data.frame(tag = postnatal, average), file.path(tables, "external_marker_matrix.tsv"))
cat("Saved normal-state profiles in", tables, "\n")
