# 37_nuclear/section_37l1_locus_effects.R
# Are the public enhancer and Etv1 groups distinguishable in Bap1 measurements?
# Unit  one external source interval with lab effects and a mask per comparison
# Inputs  37b regions, 37k2 lab profiles, 37k3 public signals and 20a library identities
# Outputs  37_nuclear/tables/locus_{effects.tsv.gz,summary.tsv,membership.rds},
#          matched_profiles.rds, public_logfc.tsv and assay libraries
# Working directory  research/R. Rscript 37_nuclear/section_37l1_locus_effects.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/intervals.R")
source("shared/precision.R")
source("37_nuclear/assay_design.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- nuclear_tracks()
pools <- dna_pools()
keys <- c("panel", "source_index", "chrom", "start", "end")
panels <- c("enh", "gene", "ac", "lab", "hgd", "etv_ac")
public_marks <- c("d4", "d8", "d14", "etv", "brd", "wt_brd")
offset <- .25
write_precise(tracks, file.path(out, "assay_libraries.tsv"))

# 37l1.1  Join on panel identity and full coordinates ----------------------
# Both measurement files originally crossed a ten-digit text boundary.
# Restore it only here. The developmental ranking uses unrounded tracks.
local <- printed_table(readRDS(file.path(out, "site_values.rds")))
external <- printed_table(readRDS(file.path(out, "public_profiles.rds"))[panel %in% panels])
stopifnot(nrow(local) == nrow(external))
for (key in keys) stopifnot(all(local[[key]] == external[[key]]))
setnames(external, public_marks, paste0("public_", public_marks))
annotations <- rbindlist(lapply(panels, function(label) {
    x <- fread(file.path(out, paste0(label, "_loci.tsv.gz")))
    x[, c("panel", "source_index") := .(label, .I - 1L)]
    x
}), fill = TRUE)
unmatched <- annotations[!local, on = keys]
print(unmatched[, .N, by = .(panel, autosomal)])
stopifnot(!any(unmatched$autosomal), !anyDuplicated(annotations, by = keys), !anyDuplicated(local, by = keys))
added <- c(keys, setdiff(names(annotations), names(local)))
measured <- merge(local, annotations[, ..added], by = keys, all.x = TRUE, sort = FALSE)
measured <- cbind(measured, external[, paste0("public_", public_marks), with = FALSE])
stopifnot(all(measured$autosomal), nrow(measured) == nrow(local))
saveRDS(measured, file.path(out, "matched_profiles.rds"))

# 37l1.2  Define the groups with public labels alone -----------------------
# A loss with Etv1 depletion sets the direction of the external reference.
# Lab genotype effects below always subtract controls from mutants.
etv <- measured$clean & measured$panel == "etv_ac"
labels <- list(etv_loss = etv & measured$direction == "loss", etv_gain = etv & measured$direction == "gain")
for (sign in c("loss", "gain")) {
    selected <- labels[[paste0("etv_", sign)]]
    labels[[paste0(sign, "_no_TSS")]] <- selected & !measured$tss_inside & !measured$cgi
    labels[[paste0(sign, "_no_domain")]] <- selected & !overlaps_bed(measured, measured[panel == "enh"])
}
for (p in c("enh", "gene", "ac", "lab", "hgd")) labels[[p]] <- measured$clean & measured$panel == p
for (g in c("strong", "weak", "NC")) labels[[g]] <- labels$enh & measured$group == g
labels$ac_long <- labels$ac & measured$width > 100000L
labels$ac_short <- labels$ac & measured$width <= 100000L
labels$enh_lab <- labels$enh & overlaps_bed(measured, measured[panel == "lab"])
labels$enh_other <- labels$enh & !labels$enh_lab
stopifnot(!anyNA(unlist(labels)))
saveRDS(labels, file.path(out, "locus_membership.rds"))
print(vapply(labels, sum, 0))

# Four offsets test the agreement between the selected H3K27ac intervals
# and the pooled signal track supplied for the same perturbation.
check <- measured[etv]
diagnostics <- rbindlist(lapply(c(0, .02, .05, .1), function(pc) {
    use <- check[public_etv + pc > 0 & public_d8 + pc > 0]
    ratio <- log2((use$public_etv + pc) / (use$public_d8 + pc))
    data.table(offset = pc, n = nrow(use), rho = cor(use$logFC, ratio, method = "spearman"),
               same_sign = sum(use$logFC * ratio > 0))
}))
print(diagnostics)
write_precise(diagnostics, file.path(out, "public_logfc.tsv"))

# 37l1.3  Keep the baseline and effect for each mark at every locus --------
# Histone and accessibility changes use log2 ratios. DNA effects subtract
# mean percentages. The share uses the ratio of the two group means.
# The original row reduction added the four DNA contributions in
# library order. Extended precision in rowMeans can turn a zero into
# an apparent loss at the last decimal, affecting strict sign counts.
ordered_average <- function(m) Reduce("+", as.list(as.data.frame(m))) / ncol(m)
loci <- list()
for (mark in sort(unique(tracks$mark))) {
    for (age in sort(unique(tracks$stage[tracks$mark == mark]))) {
        rows <- tracks$mark == mark & tracks$stage == age
        control <- tracks$track[rows & tracks$condition == "ctrl"]
        mutant <- tracks$track[rows & tracks$condition == "mut"]
        mean_ctrl <- ordered_average(measured[, ..control])
        mean_mut <- ordered_average(measured[, ..mutant])
        label <- paste(age, mark, sep = "_")
        loci[[label]] <- log2((mean_mut + offset) / (mean_ctrl + offset))
        loci[[paste0(label, "_base")]] <- log2(mean_ctrl + offset)
    }
}
dna <- dna_percent(as.data.frame(measured), pools)
for (age in unique(pools$stage)) {
    ctrl <- pools$stage == age & pools$condition == "control"
    mut <- pools$stage == age & pools$condition == "mutant"
    for (name in c("mc", "hmc")) {
        a <- ordered_average(dna[[name]][, mut])
        b <- ordered_average(dna[[name]][, ctrl])
        loci[[paste(age, name, sep = "_")]] <- a - b
        loci[[paste(age, name, "base", sep = "_")]] <- b
    }
    loci[[paste0(age, "_sum")]] <- loci[[paste0(age, "_mc")]] + loci[[paste0(age, "_hmc")]]
    share <- function(rows) {
        h <- ordered_average(dna$hmc[, rows])
        m <- ordered_average(dna$mc[, rows])
        h / (m + h)
    }
    loci[[paste0(age, "_share")]] <- 100 * (share(mut) - share(ctrl))
}
metadata <- c("chrom", "start", "end", "panel", "source_index", "clean", "locus", "logFC",
              "group", "direction", "nref", "ncg", paste0("public_", public_marks))
effects <- cbind(measured[, ..metadata], as.data.table(loci))
write_precise(effects, file.path(out, "locus_effects.tsv.gz"))

# 37l1.4  A distribution across regions is descriptive. Section 37l2
# returns to biological libraries for the uncertainty intervals.
summaries <- rbindlist(lapply(names(labels), function(group) {
    rbindlist(lapply(names(loci), function(measurement) {
        selected <- labels[[group]]
        if (grepl("_(mc|hmc|sum|share)($|_)", measurement)) selected <- selected & measured$ncg >= 3L
        y <- loci[[measurement]][selected]
        y <- y[!is.na(y)]
        data.table(group, measurement, n = length(y), positive = sum(y > 0), negative = sum(y < 0),
                   mean = mean(y), median = median(y), p25 = quantile(y, .25), p75 = quantile(y, .75))
    }))
}))
print(summaries[group %in% c("enh", "gene") & measurement %in% c("adult_sum", "adult_ac")])
write_precise(summaries, file.path(out, "locus_summary.tsv"))
cat("Saved per-locus changes and full group definitions in", out, "\n")
