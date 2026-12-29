# Compare the corrected assignments against independent integer totals
# derived directly from the deposited library-level PC1. Validate every
# changed region's counts, all unaffected rows and all paired support.
source("verification/contacts/architecture.R")
source("shared/formats.R")
masks <- readRDS(file.path(tables36, "site_masks_exact.rds"))
pc <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet"))
paired <- fread(file.path(original36, "matched.tsv.gz"))[form == "mid"]
checks <- list()
old <- fread(file.path(tables36, "within_regions.tsv"))
new <- fread(file.path(tables36, "within_exact.tsv"))
local <- c("small","follow","follow_small")
checks$unchanged <- check_columns(new[!mask %in% local], old[!mask %in% local], "unchanged masks")
detail <- fread(file.path(tables36, "sites_exact.tsv.gz"))
corrected <- fread(file.path(tables36, "within_exact_support.tsv.gz"))
for (ch in names(masks)) {
    raw <- read_npz(file.path("/data2/codex/work/retained/cg", paste0(ch, ".npz")), c("pos","rates"))
    a <- masks[[ch]]
    bins <- pc[chrom == ch]
    k <- match(raw$pos[a$row] %/% 25000L, bins$start %/% 25000L)
    stopifnot(!anyNA(k))
    ticks <- function(age, genotype) {
        keys <- paste0(age, "_", genotype, "_M", 1:3)
        rowSums(round(as.matrix(bins[k, ..keys]) * 1000))
    }
    c0 <- ticks("P13", "ctrl")
    m0 <- ticks("P13", "mut")
    c1 <- ticks("adult", "ctrl")
    m1 <- ticks("adult", "mut")
    up <- a$idx %in% paired$gain_idx
    follow <- ifelse(up, c1 > c0 & m1 > m0, c1 < c0 & m1 < m0)
    small <- pmax(abs(m0 - c0), abs(m1 - c1)) <= 299
    tests <- list(small = small, follow = follow, follow_small = small & follow)
    checks[[ch]] <- check_columns(a$masks, tests, paste(ch, "integer PC1"))
    for (name in local) {
        use <- tests[[name]]
        counts <- as.data.table(table(a$idx[use]))
        setnames(counts, c("idx","sites"))
        counts[, idx := as.integer(as.character(idx))]
        measured <- detail[mask == name & idx %in% a$idx, .(idx, sites)]
        checks[[paste(ch, name)]] <- check_columns(measured, counts, paste(ch, name), "idx")
    }
}
stopifnot(all(corrected$both == (pmin(corrected$gain_sites, corrected$loss_sites) >= 100L)))
write_comparisons(checks, "36h4b.tsv")
