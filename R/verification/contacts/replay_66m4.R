# Rscript verification/contacts/replay_66m4.R
# The first spatial-ratio implementation passed only ATAC elements to
# the three-assay function. Reproduce the empty H3K27ac arm and the
# original minimum error. Compare exact current and historical signs.
source("verification/contacts/compare.R")
source("66_noncg/spatial_assays.R")
x <- spatial_sites("historical")
atac <- x[assay == "atac"]
missing <- atac[assay == "ac"]
stopifnot(nrow(missing) == 0L,nrow(x[assay == "ac"]) > 0L)
np <- reticulate::import("numpy",convert = FALSE)
message <- tryCatch({
    np$min(np$empty(reticulate::tuple(0L,3L,30L)))
    NA_character_
},error = function(e) conditionMessage(e))
text <- "zero-size array to reduction operation minimum which has no identity"
history <- readLines("../investigations/noncg/logs/spatial_ratio.log")
stopifnot(grepl(text,message,fixed = TRUE),any(grepl(text,history,fixed = TRUE)))
print(message)
a <- spatial_sites("exact")
b <- spatial_sites("packed")
records <- list()
for (label in c("atac","ub","ac")) {
    earlier <- x[assay == label]
    restored <- b[assay == label]
    direct <- a[assay == label]
    stopifnot(identical(earlier$id,direct$id),identical(earlier$id,restored$id))
    metadata <- readRDS(file.path("40_spatial/panels",paste0(label,"_metadata.rds")))
    pos <- match(direct$row,metadata$row)
    original <- read_npz(file.path("/data2/codex/work/retained/spatial",paste0(label,".npz")))
    stopifnot(all(original$row[pos] == direct$row))
    for (field in spatial_context_fields) {
        z <- strsplit(field,"_",fixed = TRUE)[[1L]]
        zone <- if (z[1] == "core") 1L else 3L
        mark <- if (z[2] == "mc") 1L else 2L
        values <- original$pp[pos,zone,9:16,mark]
        counts <- original$n[pos,zone]
        total <- round(values * counts * 10)
        exact <- (rowSums(total[,5:8])-rowSums(total[,1:4])) / (40 * counts)
        stopifnot(identical(as.numeric(direct[[field]]),as.numeric(exact)))
        average <- function(j) float32(float32(float32(values[,j] + values[,j+1L]) +
                                       values[,j+2L]) + values[,j+3L]) / 4
        stopifnot(all(restored[[field]] == float32(average(5L) - average(1L))))
        records[[paste(label,field)]] <- data.table(assay = label,field,n = length(counts),
            packed_differs = sum(earlier[[field]] != restored[[field]]),
            packed_sign = sum(sign(earlier[[field]]) != sign(restored[[field]])),
            exact_sign = sum(sign(earlier[[field]]) != sign(exact)),zero = sum(exact == 0))
    }
}
print(rbindlist(records))
write_precise(rbindlist(records),"verification/contacts/66m_versions.tsv")
