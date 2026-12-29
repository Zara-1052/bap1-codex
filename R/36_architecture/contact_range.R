# 36_architecture/contact_range.R
# Assign each unordered edge to both source endpoints. The same-bin count
# enters once in this range analysis. A later by-offset analysis explicitly
# doubles it to count both endpoints instead.
source("36_architecture/megabases.R")
source("36_architecture/public_pool.R")

# These aggregate maps use raw public contacts. Only the lab maps have a
# second, balanced input. The X:A split is reunited for age comparisons.
contact_counts <- function(label, form = "raw", out = "36_architecture/tables") {
    if (grepl("^(P13|adult)_(ctrl|mut)_M[123]$", label)) {
        return(readRDS(file.path(out, "maps", paste0(label, ".rds")))[[form]])
    }
    if (grepl("^(wt|ko)Rep[123]$", label)) {
        return(readRDS(file.path(out, "chd4", paste0(label, ".rds"))))
    }
    pooled <- list(B14 = c("B14L","B14H"), B56 = c("B56L","B56H"),
          F14 = c("F14L","F14H"), F56 = c("F56L","F56H"),
          old = c("B365","B385","B637"), D = c("D64","D84"))
    members <- if (label %in% names(pooled)) pooled[[label]] else label
    Reduce(`+`, lapply(members, tan_pool))
}

range_bands <- function(grid, regions, partners) {
    targets <- if (partners == "common") regions$idx + 1L else which(grid$aut)
    other <- grid[targets]
    same <- outer(regions$chrom, other$chrom, "==")
    distance <- abs(outer(regions$center, other$center, "-")) / 1e6
    bands <- list(trans = !same, local = same & distance == 0,
       near = same & distance > 0 & distance < 10,
       short = same & distance > 0 & distance < 3, mid = same & distance >= 3 & distance < 10,
       u10 = same & distance >= 10, u20 = same & distance >= 20, u40 = same & distance >= 40,
       u5 = same & distance >= 5)
    list(rows = regions$idx + 1L, targets = targets, bands = bands)
}
contact_amount <- function(map, assignment) {
    cells <- map[assignment$rows, assignment$targets, drop = FALSE]
    counts <- lapply(assignment$bands, function(mask) rowSums(cells * mask))
    stopifnot(all(abs(counts$short + counts$mid - counts$near) < 1e-8))
    counts
}

# Write the threshold in each name. A ratio is undefined when either
# count is zero. "share" uses all trans and nonself cis contacts.
range_ratios <- function(amount) {
    pairs <- list(c("u10","trans"), c("u10","near"), c("trans","near"),
              c("u10","local"), c("trans","local"), c("u5","trans"),
              c("u20","trans"), c("u40","trans"), c("u10","short"), c("u10","mid"))
    scores <- list()
    for (pair in pairs) {
        numerator <- amount[[pair[1]]]
        denominator <- amount[[pair[2]]]
        valid <- numerator > 0 & denominator > 0
        result <- rep(NA_real_, length(valid))
        result[valid] <- log2(numerator[valid] / denominator[valid])
        scores[[paste(pair, collapse = "_")]] <- result
    }
    scores$share <- 100 * amount$u10 / (amount$trans + amount$u10 + amount$near)
    scores
}
range_values <- function(regions, profiles) {
    values <- data.table(idx = regions$idx)
    for (sample in names(profiles)) {
        for (metric in names(profiles[[sample]])) {
            set(values, j = paste(sample, metric, sep = "__"), value = profiles[[sample]][[metric]])
        }
    }
    values
}
