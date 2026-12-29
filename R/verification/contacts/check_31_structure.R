# Rscript verification/contacts/check_31_structure.R
# Reconstruct the pre-merge target coordinates, then compare raw and masked
# dimensions and multiplicities for all original adult structural inputs.
source("31_panels/panel_intervals.R")
source("verification/contacts/compare.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
base <- file.path(lab, "workdir/overlap/runs")
paper <- file.path(lab, "hic/cool/paper")
old <- "../reviews/paper_versions"
dec <- "261206_TAD_chr1chr2_fix"
nov <- "261101_HM_in_loops"
oct <- "261026_loops_diffhic3x3"
folder <- "31_panels/tables"
regions <- readRDS(file.path(folder, "panel_regions.rds"))
bins <- readRDS(file.path(folder, "adult_compartments.rds"))
pairs <- fread("30_loops/tables/membership.tsv.gz")[rule == "historical"]
record <- function(run, name, input, merge = FALSE) {
    observed <- read_autosomes(file.path(base, run, "beds", paste0(name, ".bed")))
    expected <- if (merge) merge_bed(input) else input[, ..bed_key]
    stopifnot(!anyDuplicated(expected, by = bed_key), !anyDuplicated(observed, by = bed_key))
    n <- if (startsWith(name, "TAD")) nrow(observed) else sum(!hits(observed, regions$mask))
    data.table(run, name, raw_inputs = nrow(input), expected_rows = nrow(expected), staged_rows = nrow(observed),
               retained_rows = n, only_expected = sum(!same_interval(expected, observed)),
               only_staged = sum(!same_interval(observed, expected)))
}
checks <- list()
for (side in c("all", "up", "down", "invariant")) {
    d <- regions$tads
    d[, invariant := !up & !down]
    if (side != "all") d <- d[d[[side]]]
    checks[[paste("tads", side)]] <- record(dec, paste0("TAD_", side), d)
    z <- pairs
    if (side != "all") {
        dir <- switch(side, up = "up_in_mutant", down = "down_in_mutant", invariant = "non_significant")
        z <- pairs[direction == dir]
    }
    arms <- rbind(z[, .(chrom = chr1, start = start1, end = end1)], z[, .(chrom = chr2, start = start2, end = end2)])
    checks[[paste("loops", side)]] <- record(oct, paste0("loops_", side), arms, TRUE)
}
for (state in c("A_cmpt", "B_cmpt", "PC1_up", "PC1_down")) {
    d <- bins[bins[[state]]]
    checks[[state]] <- record(dec, state, d, TRUE)
    cat(state, sum(d$ctrl * d$mut < 0), "bins change sign among", nrow(d), "\n")
}
for (mk in c("ATAC", "K119ub", "K27ac", "K27me3")) {
    name <- paste0(mk, "_consensus")
    sites <- read_autosomes(file.path(paper, "reference/peaks/consensus/Epi", paste0(name, ".bed")))
    checks[[name]] <- record(dec, name, sites)
}
shared <- list()
for (pair in list(c(dec, nov), c(dec, oct), c(nov, oct))) {
    a <- file.path(base, pair[1], "beds")
    b <- file.path(base, pair[2], "beds")
    for (name in intersect(list.files(a, pattern = "[.]bed$"), list.files(b, pattern = "[.]bed$"))) {
        p <- file.path(a, name)
        q <- file.path(b, name)
        x <- read_autosomes(p)
        y <- read_autosomes(q)
        setorderv(x, bed_key)
        setorderv(y, bed_key)
        shared[[paste(pair[1], pair[2], name)]] <- data.table(run_a = pair[1], run_b = pair[2], name,
            same_bytes = length(unique(tools::md5sum(c(p, q)))) == 1L, same_intervals = isTRUE(all.equal(x, y)))
    }
}
compared <- rbindlist(checks)
shared <- rbindlist(shared)
fwrite(compared, "verification/contacts/31_structural_inputs.tsv", sep = "\t")
fwrite(shared, "verification/contacts/31_shared_beds.tsv", sep = "\t")
write_comparisons(list(check_columns(compared, fread(file.path(old, "structural_inputs.tsv")),
    "reconstructed source sets", c("run", "name")), check_columns(shared, fread(file.path(old, "shared_beds.tsv")),
    "shared inputs", c("run_a", "run_b", "name"))), "31_structural_checks.tsv")
