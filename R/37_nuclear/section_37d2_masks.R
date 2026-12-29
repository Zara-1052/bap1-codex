# 37_nuclear/section_37d2_masks.R
# Does each Hi-C comparison measure the same bases across perturbations?
# Unit  one 25 or 100 kb autosomal bin and its overlap with a panel
# Inputs  14a long transcripts, 32b depth, 37b loci, 37c and 37d1 maps, 100 kb lab Coolers
# Outputs  37_nuclear/tables/{study}_grid.rds, _sources.tsv, _support.tsv and _coverage.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37d2_masks.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
setDTthreads(1L)
source("shared/precision.R")
source("37_nuclear/map_support.R")
out <- "37_nuclear/tables"
lab <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/cooltools/mark_saddle",
                 "dev_comparison/data/replicate_validation/coolers")
transcripts <- "14_perturbations/tables/long_transcripts.tsv.gz"
unions <- nuclear_panels(out, transcripts)
studies <- c("lab100", "public_unmasked", "public_extended", "public_common", "lab25")
requested <- Sys.getenv("HIC_NUCLEAR_STUDIES", "")
if (nzchar(requested)) studies <- strsplit(requested, ",", fixed = TRUE)[[1]]

# 37d2.1  Contrast individual and common masks ------------------------------
# First four public maps reproduce the Etv1 workbook check. Three additional
# maps measure other perturbations. Restrict to a common mask only for the
# seven-map sensitivity and the two lab studies.
public <- fread(file.path(out, "public_maps.tsv"))
public[, normalization := "KR"]
depth <- fread("32_promoters/tables/map_depth.tsv")
samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
depth <- depth[order(match(age, c("P13", "adult")), match(sample, samples))]
lab100 <- depth[, .(sample = paste0(age, "_", sample),
                    file = file.path(lab, "100kb", age, paste0(sample, ".100kb.cool")),
                    total, resolution = 100000L, normalization = "weight")]
maps <- list(lab100 = lab100, public_unmasked = public[1:4], public_extended = public[5:7], public_common = public)
if ("lab25" %in% studies) {
    fresh <- fread(file.path(out, "lab25.tsv"))
    fresh <- fresh[order(match(age, c("P13", "adult")), match(sample, samples))]
    stopifnot(identical(depth$total, fresh$total))
    maps$lab25 <- fresh[, .(sample = paste0(age, "_", sample), file = path,
                           total, resolution = 25000L, normalization = "GW_ICE")]
}
stopifnot(all(studies %in% names(maps)))

# 37d2.2  Fraction of a bin covered by the panel union ----------------------
# The table records the same common mask for all sources in a study. In the
# public per-map tests, coverage instead reports the mask actually used.
example <- prepare_support(maps[[studies[1]]], studies[1], unions)
show <- which(example$fraction[, "enh"] > 0)[1:5]
print(cbind(example$bins[show], enh = example$fraction[show, "enh"],
            clean = example$clean[show], retained = example$chosen[show, 1L]))
for (label in studies) {
    grid <- if (label == studies[1]) example else prepare_support(maps[[label]], label, unions)
    print(grid$sources[, .(sample, normalization, divisive, autosomal_valid, within_scale, common)])
    print(grid$support[panel %in% c("enh", "gene")])
    saveRDS(grid, file.path(out, paste0(label, "_grid.rds")))
    for (name in c("sources", "support", "coverage")) {
        write_precise(grid[[name]], file.path(out, paste0(label, "_", name, ".tsv")))
    }
}
cat("Saved the exact map order, balancing factors, masks and fractions in", out, "\n")
