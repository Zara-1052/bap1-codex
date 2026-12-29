# 36_architecture/section_36j2_crossing_pixels.R
# Does a candidate boundary coincide with reduced lab contacts crossing it?
# Unit  a 25 kb window in one of twelve samples, using one flank width
# Inputs  36j1 S6, 33a PC1 eligibility, 35a chromosome-specific O/E bands
# Outputs  36_architecture/tables/{boundary_ice.tsv.gz,boundary_raw.tsv.gz,
#          insulation_ice.rds,insulation_raw.rds,boundary_support.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36j2_crossing_pixels.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("36_architecture/boundaries.R")
setDTthreads(1L)
out <- "36_architecture/tables"
root <- "35_partners/tables/band25"
s6 <- readRDS(file.path(out, "s6.rds"))
pc <- readRDS("33_compartments/tables/pc1_bins.rds")
grid <- readRDS(file.path(out, "grid.rds"))
libraries <- fread(file.path(out, "libraries.tsv"))$id
flanks <- c(4L,8L,16L)
keys <- c("chrom","start","end")
schemes <- c("ice","raw")

# 36j2.1  Hold the deposited coordinates fixed during Hi-C measurement ---
# Printed S labels stay beside those coordinates only for the historical
# negative control. Section 36j3 performs the reattachment by coordinate.
printed <- stage_probabilities(s6, FALSE)
clean <- pc[clean == TRUE, .(chrom, start, end, clean)]
stopifnot(!anyDuplicated(clean, by = keys))
candidates <- merge(printed, clean, by = keys, sort = TRUE)
cat(nrow(printed), "deposited positions and", nrow(candidates), "on the clean grid\n")
summaries <- list()

# 36j2.2  Skip the central candidate and use 100, 200 or 400 kb per side --
# The O/E bands at offset 1 begin in column 1. Contact pairs with offsets
# 2 through 2k bridge the candidate. Insulation is −log₂ mean O/E. A
# strong crossing barrier therefore has a larger positive score.
for (scheme in schemes) {
    central <- local <- list()
    for (ch in paste0("chr", 1:19)) {
        read_band <- function(age) {
            file <- file.path(root, paste0(age, "_", scheme, "_", ch, ".rds"))
            data <- readRDS(file)
            stopifnot(data$age == age, data$method == scheme, data$chrom == ch,
                     all(data$start == (seq_along(data$start) - 1L) * 25000L))
            data$oe
        }
        young <- read_band("P13")
        adult <- read_band("adult")
        stopifnot(identical(c(paste0("P13_",dimnames(young)[[3]]),
                              paste0("adult_",dimnames(adult)[[3]])), libraries))
        n <- grid[chrom == ch, bases[1L]] %/% 25000L
        stopifnot(dim(young)[1] >= n)
        positions <- candidates[chrom == ch]
        index <- positions$start %/% 25000L + 1L
        stopifnot(min(index) > 16L, max(index) <= dim(young)[1])
        neighbors <- positions[, ..keys]
        for (k in flanks) {
            profile <- insulation(young, adult, k, libraries)
            columns <- paste0("w", k, "_", libraries)
            positions[, (columns) := as.data.table(profile$values[index, , drop = FALSE])]
            set(positions, j = paste0("n", k), value = profile$n[index])
            # 36j2.3  Test the central score against two flanking scores -
            # All three centers must lie at least 16 bins inside this
            # chromosome. Do not shift across a missing chromosome end.
            distance <- k + 1L
            inside <- index - distance > 16L & index + distance <= n - 16L
            compare <- matrix(NA_real_, nrow(positions), length(libraries))
            i <- index[inside]
            compare[inside, ] <- profile$values[i, ] -
                (profile$values[i - distance, ] + profile$values[i + distance, ]) / 2
            neighbors[, (columns) := as.data.table(compare)]
            summaries[[length(summaries) + 1L]] <- data.table(scheme, chrom = ch, flank_bins = k,
                 n = nrow(positions), center = sum(complete.cases(profile$values[index, ])),
                 flanks = sum(complete.cases(compare)))
        }
        central[[ch]] <- positions
        local[[ch]] <- neighbors
        cat(scheme, ch, nrow(positions), "candidates\n")
    }
    main <- rbindlist(central)
    setorder(main, chrom, start)
    for (key in keys) stopifnot(identical(main[[key]], candidates[[key]]))
    background <- rbindlist(local)
    saveRDS(list(candidates = main, local = background), file.path(out, paste0("insulation_", scheme, ".rds")))
    write_precise(main, file.path(out, paste0("boundary_", scheme, ".tsv.gz")))
}
support <- rbindlist(summaries)
print(support[, .(central = sum(center), local = sum(flanks)), by = .(scheme, flank_bins)])
write_precise(support, file.path(out, "boundary_support.tsv"))
cat("Saved central and locally adjusted insulation scores in", out, "\n")
