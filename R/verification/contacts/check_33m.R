# Rscript verification/contacts/check_33m.R
# Check the full Figure 4 staging responsibilities. A, C, D/E and I are
# pass-through files. B bundles the four supplied arrays. F, G and H
# use scientific assignments and therefore have independent calculations.
source("verification/contacts/compare.R")
source("shared/formats.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
paper <- file.path(lab,"hic/cool/paper")
res <- file.path(paper,"Figure4_development/results")
out <- "33_compartments/tables"
copies <- data.table(earlier = c("dev_distance_decay_10kb.csv","dev_compartment_segregation.csv",
          "mark_selfassoc_dev.csv","flip_loci_master.csv"), staged = c("F4A_distance_decay_10kb.csv",
          "F4C_compartment_segregation.csv","F4DE_mark_selfassoc_dev.csv","F4I_flip_loci_master.csv"))
hash <- function(p) digest::digest(file = p, algo = "sha256")
copies[, before := vapply(file.path(res, earlier), hash, "")]
copies[, after := vapply(file.path(res, staged), hash, "")]
print(copies[, .(staged, identical = before == after)])
stopifnot(all(copies$before == copies$after))
write_precise(copies,"verification/contacts/33m_copies.tsv")
bundle <- read_npz(file.path(res, "F4B_compartment_saddle.npz"))
tests <- list()
for (name in names(bundle)) {
    x <- read_npy(file.path(res, paste0("saddle_", name, "_ctrl.npy")))
    stopifnot(identical(dim(x), dim(bundle[[name]])))
    tests[[name]] <- check_columns(data.table(value = as.vector(x)), data.table(value = as.vector(bundle[[name]])), name)
}
# Every current BED must equal the earlier laboratory copy.
files <- c("P12/P12_K119ub_ctrl.bed", "P12/P12_K27me3_ctrl.bed", "P12/P12_K27ac_ctrl.bed",
           "Epi/K119ub_ctrl_v3.bed", "Epi/K27me3_ctrl.bed", "Epi/K27ac_ctrl.bed")
stopifnot(all(vapply(file.path(paper, "reference/peaks/consensus",files), hash, "") ==
          vapply(file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus",files), hash, "")))
# F4F contains no coordinates. Its full sequence and distinct bin output
# order are compared, preserving the natural BED occurrence order.
f <- fread(file.path(out, "costate_bins.tsv.gz"))
tests$F <- check_columns(f, fread(file.path(res,"F4F_pc1_by_costate.csv")), "4F staged", tolerance = 1e-14)
detail <- fread(file.path(out,"costate_summary.tsv"))[definition == "midpoint"]
tab <- merge(detail[cond == "control", .(cls, tp, n_peaks, PC1_WT_med = peak_median, frac_B = peak_frac_B)],
             detail[cond == "cKO", .(cls,tp, PC1_KO_med = peak_median)], by = c("cls","tp"))
ref <- fread(file.path(res,"pc1_insulation_by_class/pc1_by_costate_peaklevel.csv"))
tests$all_classes <- check_columns(tab, ref, "4F prior peak-weighted classes", keys = c("cls","tp"), exact = "n_peaks", tolerance = 1e-14)
pc <- readRDS(file.path(out,"pc1_bins.rds"))
h <- pc[both_old == TRUE, .(chrom,start,p13_WT = P13_ctrl, adult_WT = adult_ctrl, flip_AtoB = flip)]
h <- h[order(as.integer(sub("chr","",chrom)), start)]
tests$H <- check_columns(h, fread(file.path(res,"F4H_k27me3_bothage_flip.csv")), "4H current sorted",
                         exact = c("chrom","start","flip_AtoB"), tolerance = 1e-14)
write_comparisons(tests,"33m.tsv")
