# 31_panels/section_31b_compartments.R
# How many valid compartment bins disappear when masking follows merging?
# Unit  a 25 kb HOMER bin, a whole TAD, or an already tested RNA gene body
# Inputs  the two HOMER tables, manuscript mask, TAD inclusion and staged RNA BEDs
# Outputs  tables/{P13,adult}_compartments.rds, masking.tsv, panel_regions.rds
# Working directory  research/R. Rscript 31_panels/section_31b_compartments.R
source("31_panels/panel_intervals.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
paper <- file.path(lab, "hic/cool/paper")
panel_runs <- file.path(lab, "workdir/overlap/runs")
output <- "31_panels/tables"
mask <- read_autosomes(file.path(paper, "reference/masks/mm10_permutation_mask.bed"))
homer <- file.path(paper, "reference/homer")
control <- paste0("ctrl_M", 1:3)
mutant <- paste0("mut_M", 1:3)
features <- c("A_cmpt", "B_cmpt", "PC1_up", "PC1_down")

# 31b.1  Match the six header labels before computing genotype means ---------
# The reported adjusted P values belong to the supplied HOMER comparison.
# Positive control PC1 marks A. A significant shift need not cross zero.
read_pc1 <- function(tp) {
    path <- file.path(homer, paste0(tp, "_compartments.txt"))
    header <- names(fread(path, nrows = 0L))
    columns <- match("Difference", header) - 6:1
    tracks <- header[columns]
    labels <- c(control, mutant)
    stopifnot(all(mapply(function(s, n) grepl(paste0("/", s, "/"), n, fixed = TRUE),
                         labels, tracks)), all(grepl("PC1", tracks)))
    d <- fread(path, select = c("seqnames", "start", "end", tracks, "Difference", "p.adj"))
    setnames(d, c("seqnames", tracks), c("chrom", labels))
    d <- d[chrom %in% autosomes]
    stopifnot(!anyNA(d), !anyDuplicated(d, by = bed_key),
              all(d$start %% 25000L == 0L), all(d$end - d$start == 25000L))
    # Explicit left-to-right double precision addition reproduces the
    # historical comparison at ties. R rowMeans may use extra precision.
    d[, ctrl := (ctrl_M1 + ctrl_M2 + ctrl_M3) / 3]
    d[, mut := (mut_M1 + mut_M2 + mut_M3) / 3]
    stopifnot(all(abs(as.matrix(d[, c(control, mutant), with = FALSE]) * 1000 -
                      round(as.matrix(d[, c(control, mutant), with = FALSE]) * 1000)) < 1e-8))
    # The input PC1 values were printed to three decimals. Count exact
    # zero sums separately so a floating residual cannot decide their sign.
    d[, ctrl_milli := round(1000 * ctrl_M1) + round(1000 * ctrl_M2) + round(1000 * ctrl_M3)]
    d[, mut_milli := round(1000 * mut_M1) + round(1000 * mut_M2) + round(1000 * mut_M3)]
    d[, change := mut - ctrl]
    cat(tp, nrow(d), "bins. Largest difference from reported PC1 change",
        max(abs(d$change - d$Difference)), "\n")
    stopifnot(max(abs(d$change - d$Difference)) < 1e-8)
    d[, A_cmpt := ctrl > 0]
    d[, B_cmpt := ctrl < 0]
    d[, PC1_up := Difference > 0 & p.adj < .05]
    d[, PC1_down := Difference < 0 & p.adj < .05]
    d[, clean := !hits(d, mask)]
    d
}
adult <- read_pc1("adult")
early <- read_pc1("P13")
print(adult[PC1_up & B_cmpt & mut < 0][1])
zero_bins <- rbind(adult[ctrl_milli == 0 | mut_milli == 0][, stage := "adult"],
                   early[ctrl_milli == 0 | mut_milli == 0][, stage := "P13"])
print(zero_bins[, .(positions = .N, residual_A_or_B = sum(ctrl_milli == 0 & ctrl != 0)), by = stage])
fwrite(zero_bins, file.path(output, "pc1_zero_sums.tsv"), sep = "\t")

# 31b.2  Compare masking whole domains with masking the original bins --------
# A masked bin inside a contiguous block could exclude its clean neighbours.
# Store the exact locations of every additional loss before constructing targets.
masking <- targets <- list()
for (tp in c("adult", "P13")) {
    bins <- if (tp == "adult") adult else early
    by_bin <- prior <- list()
    for (status in features) {
        selected <- bins[[status]]
        merged <- merge_bed(bins[selected])
        old <- unmasked(merged, mask)
        clean_rows <- bins[selected & clean, ..bed_key]
        after <- hits(bins, old)
        lost <- selected & bins$clean & !after
        stopifnot(!any(after & !(selected & bins$clean)))
        bins[, (paste0("lost_", status)) := lost]
        key <- if (tp == "adult") status else paste0(status, "_P13")
        masking[[key]] <- data.table(target = key, total = sum(selected), clean_bins = nrow(clean_rows),
            clean_after_merge = sum(after), extra_loss = sum(lost), merged = nrow(merged),
            retained_merged = nrow(old))
        prior[[key]] <- old
        by_bin[[key]] <- clean_rows
    }
    targets[[tp]] <- list(old = prior, by_bin = by_bin, measured = bins[clean == TRUE, ..bed_key])
    saveRDS(bins, file.path(output, paste0(tp, "_compartments.rds")))
}
masking_table <- rbindlist(masking)
print(masking_table)
print(adult[lost_A_cmpt == TRUE][1])
fwrite(masking_table, file.path(output, "masking.tsv"), sep = "\t")

# 31b.3  Keep whole TADs. Attach RNA status by exact interval membership -----
# TAD inclusion and PC1 measure distinct outcomes. The original TAD comparison
# requires both adjusted P below .05 and an absolute difference of at least .1.
tad_source <- fread(file.path(paper, "Figure1_domain_remodeling/results/LIVE_tad_inclusion_volcano.csv"))
tads <- tad_source[, .(chrom = seqnames, start, end, up = p.adj < .05 & Difference >= .1,
                       down = p.adj < .05 & Difference <= -.1)]
stopifnot(!anyDuplicated(tads, by = bed_key), all(tads$up == (tad_source$category == "up")),
          all(tads$down == (tad_source$category == "down")))
genes <- list()
for (tp in c("adult", "P13")) {
    run <- if (tp == "adult") "261206_TAD_chr1chr2_fix" else "261105_P13_HM_in_cmpt"
    folder <- file.path(panel_runs, run, "beds")
    bodies <- unmasked(read_autosomes(file.path(folder, "DEG_all.bed")), mask)
    stopifnot(!anyDuplicated(bodies, by = bed_key))
    for (change in c("up", "down")) {
        selected <- unmasked(read_autosomes(file.path(folder, paste0("DEG_", change, ".bed"))), mask)
        bodies[, (change) := same_interval(bodies, selected)]
        stopifnot(sum(bodies[[change]]) == nrow(selected))
    }
    stopifnot(!any(bodies$up & bodies$down))
    genes[[tp]] <- bodies
    cat(tp, nrow(bodies), "measured genes with", sum(bodies$up), "higher and", sum(bodies$down), "lower RNA\n")
}
saveRDS(list(mask = mask, targets = targets, tads = tads, genes = genes), file.path(output, "panel_regions.rds"))
cat("Saved coordinate keys and masking consequences in", output, "\n")
