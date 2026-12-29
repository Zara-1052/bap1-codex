# 36_architecture/section_36c2_lab_profiles.R
# Does a higher partner CpG density reflect a change in contacts near or far?
# Unit  one supported window in one lab Hi-C library
# Inputs  36a2 raw and balanced matrices, 36c1 common mask and 33 measurements
# Outputs  36_architecture/tables/{lab_profiles.rds,lab_profiles.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36c2_lab_profiles.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/megabases.R")
source("36_architecture/measurement_tables.R")
source("36_architecture/partner_density.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "grid.rds"))
reference <- after_export(readRDS(file.path(out, "reference.rds")))
libraries <- fread(file.path(out, "libraries.tsv"))$id
use <- reference$valid
masks <- megabase_distances(grid[use])

# 36c2.1  Work through one source and the first P13 control ----------------
# Deleting a region's self contacts leaves weights for all distinct
# partners. The first statistic includes every known partner, even X or Y.
one <- readRDS(file.path(out, "maps", paste0(libraries[1L], ".rds")))
first <- which(use)[1L]
counts <- unpack_map(one$raw, nrow(grid))[first, ]
counts[first] <- 0
partners <- grid[, .(chrom, center, cpg, count = counts)]
print(head(partners[is.finite(cpg)][order(-count)]))
example <- partners[is.finite(cpg), sum(count * cpg * 1e6) / sum(count)]
cat(libraries[1], grid$chrom[first], grid$center[first], example, "partner CpGs per million\n")

# 36c2.2  Decompose both raw and balanced counts over common partners -----
# The 33g1 weights already require the common trans support. Use the two
# broader partner definitions only for the unbalanced measurements.
profiles <- data.table(idx = grid$idx[use])
for (id in libraries) {
    maps <- readRDS(file.path(out, "maps", paste0(id, ".rds")))
    for (form in c("raw","balanced")) {
        scores <- density_scores(unpack_map(maps[[form]], nrow(grid)), grid, use, masks)
        if (form == "balanced") scores[c("color","auto")] <- NULL
        for (key in names(scores)) {
            values <- scores[[key]]
            if (any(!is.finite(values))) stop("No partners for ", id, " ", form, " ", key, " at ",
                                              profiles$idx[which(!is.finite(values))[1]])
            set(profiles, j = paste(form, key, id, sep = "_"), value = values)
        }
    }
    cat(id, nrow(profiles), "source regions\n")
}
stopifnot(abs(example - profiles$raw_color_P13_ctrl_M1[1]) < 1e-8)

# 36c2.3  Preserve PC1 and trans A/B as distinct readouts -----------------
# Neither measurement is a CpG fraction. Compound region indices are already
# aligned by their unique zero-based grid index.
for (score in c("pc","transAB")) {
    fields <- paste0(score, "_", libraries)
    profiles <- cbind(profiles, reference[use, ..fields])
}
saveRDS(profiles, file.path(out, "lab_profiles.rds"))
write_precise(profiles, file.path(out, "lab_profiles.tsv.gz"))
cat("Saved", ncol(profiles) - 1L, "lab measurements per window in", out, "\n")
