# 32_promoters/section_32h_promoter_weights.R
# Which 5 kb bins support a comparison across all six libraries of one age?
# Unit  one autosomal bin with depth and a visibility factor for each sample
# Inputs  32a ICE factors, 32b cis depth, 32d convention check and 32g clean bins
# Outputs  32_promoters/tables/contacts/{age}_{method}_weights.rds and coverage_*.tsv
# Working directory  research/R. Rscript 32_promoters/section_32h_promoter_weights.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/cooler.R")
setDTthreads(1L)
root <- "32_promoters/tables"
out <- file.path(root, "contacts")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sources <- fread(file.path(root, "cooler_sources.tsv"))
grid <- readRDS(file.path(root, "bins.rds"))[, .(chrom, start, clean)]
test <- fread(file.path(root, "ice_marginals.tsv"))
stopifnot(all(test$divided_cv < .01))
autosomes <- paste0("chr", 1:19)
samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
ages <- c("adult", "P13")
methods <- c("raw", "vc", "ice")

# 32h.1  Select depth at eligible cis separations before normalizing --------
# Depth excludes the first four diagonals. It includes every same-
# chromosome pair beyond 2 Mb even though later testing uses shorter pairs.
sample_depth <- function(tp, id) {
    label <- paste(tp, id, sep = "_")
    x <- readRDS(file.path(root, "maps", paste0(label, "_coverage.rds")))
    setDT(x)
    map <- open_cooler(sources[age == tp & sample == id, path])
    on.exit(map$close())
    index <- cooler_index(map, 5000L)
    names <- rep(index$chromosomes, diff(index$offsets))
    starts <- cooler_values(map[["bins/start"]])
    auto <- names %in% autosomes
    weights <- readRDS(file.path(root, "ice", paste0(label, "_ice.rds")))
    stopifnot(length(weights) == length(starts), all(x$chrom == names[auto]), all(x$start == starts[auto]))
    x[, ice_divisor := weights[auto]]
    x[, depth := mid + far]
    x[, reference := median(depth), by = chrom]
    stopifnot(all(x$reference > 0))
    x[, scaled := depth / reference]
    x[, covered := scaled >= .2 & scaled <= 4]
    valid <- x[covered & is.finite(ice_divisor) & ice_divisor > 0]
    rho <- cor(valid$ice_divisor, valid$scaled, method = "spearman")
    cat(tp, id, "rank correlation between coverage and native factor", rho, "\n")
    stopifnot(rho > .8)
    x[, .(chrom, start, depth, reference, scaled, covered, ice_divisor)]
}
adult_control <- sample_depth("adult", "ctrl_M1")
print(adult_control[depth > 0][1:4])

# 32h.2  Match by both chromosome and start before taking a common mask -----
# Raw counts still require a usable depth range. VC uses inverse scaled
# depth, and ICE uses inverse native factors as verified independently.
coverage <- list()
for (tp in ages) {
    depth <- setNames(lapply(samples, function(id) {
        if (tp == "adult" && id == "ctrl_M1") adult_control else sample_depth(tp, id)
    }), samples)
    for (method in methods) {
        eligible <- copy(grid)
        for (id in samples) {
            x <- depth[[id]]
            w <- switch(method, raw = rep(1, nrow(x)), vc = 1 / x$scaled, ice = 1 / x$ice_divisor)
            good <- x$covered & is.finite(w) & w > 0
            coverage[[paste(tp, method, id)]] <- data.table(age = tp, method, sample = id, n_autosomes = nrow(x),
                                    n_valid_library = sum(good), median_scaled = median(x$scaled),
                                    median_weight = median(w[good]))
            w[!good] <- 0
            index <- x[grid, on = .(chrom, start), which = TRUE]
            stopifnot(!anyNA(index), !anyDuplicated(index))
            fields <- paste(id, c("weight", "valid", "scaled"), sep = "_")
            eligible[, (fields) := list(w[index], good[index], x$scaled[index])]
        }
        tests <- paste0(samples, "_valid")
        eligible[, valid := clean & rowSums(.SD) == length(samples), .SDcols = tests]
        stopifnot(!anyNA(eligible))
        cat(tp, method, sum(eligible$valid), "/", nrow(eligible), "eligible 5 kb bins\n")
        saveRDS(eligible, file.path(out, paste0(tp, "_", method, "_weights.rds")))
    }
}
write_precise(rbindlist(coverage), file.path(root, "coverage_5kb.tsv"))
cat("Saved six masks and per-sample weight tables in", out, "\n")
