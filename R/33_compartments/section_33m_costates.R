# 33_compartments/section_33m_costates.R
# Which compartment bins support the five control mark classes in Figure 4F?
# Unit  one 25 kb bin per class, age and genotype after collapsing peak midpoints
# Inputs  original six control BEDs and 31b ordered PC1 measurements
# Outputs  33_compartments/tables/{costate_assignments.rds,costate_bins.tsv.gz,
#          costate_summary.tsv,costate_sensitivity.tsv}
# Working directory  research/R. Rscript 33_compartments/section_33m_costates.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("32_promoters/contact_intervals.R")
source("shared/precision.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
bed <- file.path(lab, "hic/cool/paper/reference/peaks/consensus")
paths <- list(P13 = c(K = "P12/P12_K119ub_ctrl.bed", M = "P12/P12_K27me3_ctrl.bed", A = "P12/P12_K27ac_ctrl.bed"),
              adult = c(K = "Epi/K119ub_ctrl_v3.bed", M = "Epi/K27me3_ctrl.bed", A = "Epi/K27ac_ctrl.bed"))
out <- "33_compartments/tables"
shown <- c("K27me3-only","cPcG","K119ub-only","ectA","K27ac-only")

# 33m.1  Ask two questions of each unmasked control peak ------------------
# The archived caller probes the midpoint of one mark inside another
# interval. Test any shared base separately without changing the focal bin.
coincident <- function(focal, beds, midpoint) {
    regions <- beds[[focal]]
    center <- (regions$start + regions$end) %/% 2L
    points <- data.table(chrom = regions$chrom, start = center, end = center + 1L)
    query <- if (midpoint) points else regions
    data.table(regions, peak = seq_len(nrow(regions)), midpoint = center, bin = center %/% 25000L * 25000L,
              hasK = overlaps_bed(query, beds$K), hasM = overlaps_bed(query, beds$M),
              hasA = overlaps_bed(query, beds$A))
}
classify <- function(beds, midpoint) {
    m <- coincident("M", beds, midpoint)
    k <- coincident("K", beds, midpoint)
    a <- coincident("A", beds, midpoint)
    # cPcG starts from H3K27me3 and ectA from H3K27ac. Each requires
    # H2AK119ub, with no exclusion on the third mark for those two classes.
    list("K27me3-only" = m[!hasK & !hasA], cPcG = m[hasK == TRUE], "K27me3-all" = m,
         "K119ub-only" = k[!hasM & !hasA], "K119ub-all" = k, ectA = a[hasK == TRUE],
         "K27ac-only" = a[!hasK & !hasM], "K27ac-all" = a)
}

# 33m.2  Keep the first peak in a bin within class. A bin may occur again
# in another class, so counts across classes cannot be added as a union.
measure <- function(groups, pc, age) {
    rows <- list()
    for (name in names(groups)) {
        d <- groups[[name]]
        d[, n_peaks := .N, by = .(chrom, bin)]
        first <- d[!duplicated(d, by = c("chrom","bin"))]
        location <- pc[first, on = .(chrom, start = bin), which = TRUE]
        first[, `:=`(ctrl = pc$ctrl[location], mut = pc$mut[location])]
        for (condition in c("control","cKO")) {
            column <- if (condition == "control") "ctrl" else "mut"
            x <- first[is.finite(get(column))]
            rows[[paste(name,condition)]] <- x[, .(cls = name, tp = age, cond = condition, PC1 = get(column),
                                          chrom, start = bin, first_peak = peak, n_peaks)]
        }
    }
    rbindlist(rows)
}
assignments <- profiles <- list()
for (age in names(paths)) {
    beds <- lapply(paths[[age]], function(name) read_contact_bed(file.path(bed, name))[chrom %in% autosomes])
    pc <- homer_samples(age)
    for (definition in c("midpoint","full")) {
        groups <- classify(beds, definition == "midpoint")
        key <- paste(age, definition)
        assignments[[key]] <- groups
        profiles[[key]] <- cbind(measure(groups, pc, age), definition)
    }
}
all <- rbindlist(profiles)
stopifnot(!anyDuplicated(all, by = c("definition","cls","tp","cond","chrom","start")))
displayed <- all[definition == "midpoint" & cls %in% shown]
print(displayed[, .N, by = .(tp, cls, cond)])
print(displayed[cls == "cPcG" & n_peaks > 1L][1])
saveRDS(assignments, file.path(out, "costate_assignments.rds"))
write_precise(displayed, file.path(out, "costate_bins.tsv.gz"))

# 33m.3  Report the size and direction of the overlap sensitivity ---------
# The earlier peak-level summary counts repeated bins once per peak.
# Replay this version with the actual peak multiplicity in each bin.
metrics <- all[, .(n_bins = .N, n_peaks = sum(n_peaks), median = median(PC1), frac_B = mean(PC1 < 0),
                   peak_median = median(rep(PC1, n_peaks)), peak_frac_B = weighted.mean(PC1 < 0, n_peaks)),
               by = .(definition, tp, cls, cond)]
print(metrics[definition == "midpoint" & cls == "cPcG", .(tp,cond,n_bins,n_peaks,median,peak_median)])
wide <- merge(metrics[definition == "midpoint"], metrics[definition == "full"],
              by = c("tp","cls","cond"), suffixes = c("_midpoint","_full"))
wide[, `:=`(change_bins = n_bins_full - n_bins_midpoint, change_median = median_full - median_midpoint)]
print(wide[cond == "control" & cls %in% shown, .(tp, cls, change_bins, change_median)])
write_precise(metrics, file.path(out, "costate_summary.tsv"))
write_precise(wide, file.path(out, "costate_sensitivity.tsv"))
cat("Saved all midpoint selections and a separate full-span comparison in", out, "\n")
