# 66_noncg/section_66h2_pair_comparisons.R
# Does protection still track GST when each comparison uses identical bases?
# Unit  gene-independent peak groups, measured in individual pilot mice or matched pairs
# Inputs  66e3 single-animal observations, 66g2 features, 66h1 paired arrays
# Outputs  66_noncg/tables/{pilot_pair_summary.tsv.gz,pilot_pair_omissions.tsv.gz,
#          pilot_pair_membership.rds}
# Working directory  research/R. Rscript 66_noncg/section_66h2_pair_comparisons.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/paired_windows.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
features <- c("GST401","GSTbroad","K119ub","K27ac","ATAC")
contexts <- list(CAC = "CAC", CA = c("CAC","CAA","CAG","CAT"), CTC = "CTC",
                 CC = "CC", CAA = "CAA", CAG = "CAG", CAT = "CAT")

# 66h2.1  Inspect a CpG-absent GST gain in the two coverage conventions -----
gst <- read_features("GST401", paired_fields)
members <- window_groups(gst, "GST401")
example <- which(members$CpGabsent & gst$group == "up")[1L]
print(gst[example, .(row, chr, start, end, Fold, nref_200, n_CAC, adult_gst_log)])
one <- read_pilot_core(gst$row[example])
print(one$n[1, , "CAC"])
one_pair <- read_paired(gst$row[example], "emseq")
print(one_pair$n[1, , "CAC"])

# 66h2.2  Repeat each selection in both chemistries. Verify every shared
# count is bounded by each library's eligible positions at that locus.
# The number of contributing loci can differ between methods. Save each
# group selection and all 19 omitted estimates for review.
results <- masks <- list()
for (mark in features) {
    d <- if (mark == "GST401") gst else read_features(mark, paired_fields)
    selections <- window_groups(d, mark)
    masks[[mark]] <- list(row = d$row, group = d$group, selected = selections)
    individual <- read_pilot_core(d$row)
    for (method in pilot_methods) {
        pairs <- read_paired(d$row, method)
        results[[paste(mark,method)]] <- compare_groups(d, mark, selections, method, individual, pairs)
        cat(mark, method, length(selections), "groups\n")
        rm(pairs)
        invisible(gc(FALSE))
    }
    rm(individual)
    invisible(gc(FALSE))
}
summary <- rbindlist(lapply(results, "[[", "summary"))
omissions <- rbindlist(lapply(results, "[[", "omissions"))
print(summary[feature == "GST401" & context == "CAC" & group == "up" & subset %in% c("CpGabsent","clean"),
   .(method,aggregation,subset,n_selected,n_locus,delta_pp,jack_chr_low,jack_chr_high)])
write_precise(summary, file.path(out, "pilot_pair_summary.tsv.gz"))
write_precise(omissions, file.path(out, "pilot_pair_omissions.tsv.gz"))
saveRDS(masks, file.path(out, "pilot_pair_membership.rds"))
cat("Saved all chemistry, group and support comparisons in", out, "\n")
