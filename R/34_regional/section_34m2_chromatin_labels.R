# 34_regional/section_34m2_chromatin_labels.R
# Are the associations exceptional under relabeling of the histone and Hi-C samples?
# Unit  one intact library over all 25 kb or 100 kb bins of its assay
# Inputs  34d, 34f and 34l3 regional DNA, chromatin and trans profiles
# Outputs  34_regional/tables/assay_{relabel,pairs,assignments,libraries}.tsv,
#          assay_strata.rds
# Working directory  research/R. Rscript 34_regional/section_34m2_chromatin_labels.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/assay_labels.R")
out <- "34_regional/tables"
d <- regional_bins(out)
raw <- regional_libraries(d, out)
metadata <- fread(file.path(out,"multi25_metadata.tsv"))
trans <- readRDS(file.path(out,"trans_axis_profile.rds"))
cat(nrow(d), "local and", nrow(trans), "trans observations\n")

# 34m2.1  Start with the six adult H2AK119ub pairs ------------------------
# Recompute the percentiles on the DNA-eligible bins. Earlier models
# ranked each library on the larger set of clean bins before the site
# threshold. Compare both versions before exchanging complete profiles.
observed_histones <- function(label) {
    selected <- metadata[stage == "adult" & mark == label][order(condition,replicate)]
    x <- column_ranks(as.matrix(raw[, selected$track, with = FALSE]))
    n <- ncol(x) %/% 2L
    stopifnot(all(selected$condition == rep(c("ctrl","mut"),each = n)))
    change <- replicate_means(x[, n + seq_len(n)]) - replicate_means(x[, seq_len(n)])
    agreement <- cor(change, d[[paste0("adult_",label,"_response")]])
    cat(label, n, "libraries per genotype, rank-change agreement", agreement, "\n")
    stopifnot(agreement > .999)
    x
}
ub <- observed_histones("ub")
first <- assay_exchange(d, ub, "ub", "raw")
print(first$summary)
print(first$pairs[outcome == "total"][1:6])
# Under the second definition, both the predictor and DNA outcome are
# centered in pooled signal and PC1 strata. Changes within similar
# starting states can differ from the global association.
fits <- list(ub_raw = first, ub_within = assay_exchange(d,ub,"ub","within"))
k36 <- observed_histones("k36me2")
tracks <- list(ub = colnames(ub), k36me2 = colnames(k36))
for (mode in c("raw","within")) {
    fits[[paste0("k36me2_",mode)]] <- assay_exchange(d,k36,"k36me2",mode)
}

# 34m2.2  Test the map under direct, centered and rank contrasts ----------
# Repeat at both ages. Four additional trans measures use the 100 kb
# intersection of the early and combined reference panels.
trans_tests <- c("raw_early_ac","balanced_early_ac","raw_AoverB","raw_coding_tss")
for (age in contact_ages) {
    tag <- paste0("PC1_",age)
    tracks[[tag]] <- paste(age,hic_libraries,sep = "_")
    measurements <- as.matrix(raw[, tracks[[tag]], with = FALSE])
    for (mode in c("raw","within","rank")) {
        fits[[paste(tag,mode)]] <- assay_exchange(d,measurements,tag,mode)
    }
    for (metric in trans_tests) {
        tag <- paste(metric,age,sep = "_")
        tracks[[tag]] <- paste(age,hic_libraries,metric,sep = "_")
        measurements <- as.matrix(trans[, tracks[[tag]], with = FALSE])
        for (mode in c("raw","within","rank")) {
            fits[[paste(tag,mode)]] <- assay_exchange(trans,measurements,tag,mode)
        }
    }
    cat(age, "complete\n")
}

# 34m2.3  Trace the zero-based control assignments back to samples -------
# 'control' and 'mutant' in the pair table are one-based within each
# genotype. The separate assignment table indexes the full library list.
library_order <- rbindlist(lapply(names(tracks), function(id) {
    labels <- tracks[[id]]
    data.table(assay = id, index = seq_along(labels) - 1L, sample = labels,
               observed = rep(c("control","mutant"), each = length(labels) / 2L))
}))
results <- rbindlist(lapply(fits, "[[", "summary"))
print(results[outcome == "fraction", .(assay,mode,rho,permutations,n_abs_ge,r_min,r_max)])
write_precise(results,file.path(out,"assay_relabel.tsv"))
write_precise(rbindlist(lapply(fits,"[[","pairs")),file.path(out,"assay_pairs.tsv"))
write_precise(rbindlist(lapply(fits,"[[","distribution")),file.path(out,"assay_assignments.tsv"))
fwrite(library_order,file.path(out,"assay_libraries.tsv"),sep = "\t")
saveRDS(list(local = d[, .(chrom,start,end)], trans = trans[, .(chrom,b100)],
             groups = lapply(fits, "[[", "strata")),file.path(out,"assay_strata.rds"))
cat("Saved all label tests, pairwise correlations and strata in",out,"\n")
