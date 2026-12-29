# 23_peak_coordinates/section_23co10_background_shape.R
# Does the estimated signal above IgG background depend on the single-base correction?
# Unit    a chromatin class or overlay within a library, then one assay pair and reference shape
# Inputs  26b, 26e and 26f with the earlier and revised overlays and 25g profiles
# Outputs IgG fractions, changed pair estimates, eligibility and effects by reference shape
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co10_background_shape.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "26_background"
original <- file.path(study,"tables")
revised <- file.path(out,study)

# 23co10.1  Separate primary classes from their H2AK119ub labels ----
# Each IgG signal is the integral of coverage over bases. The input
# antibody shares are fractions of unique fragment midpoints. Compare
# each class's territory partition before the conditional calculation.
old <- fread(file.path(original,"igg/cell_signal.tsv"))
new <- fread(file.path(revised,"igg/cell_signal.tsv"))
key <- c("genotype","class","overlay")
cells <- measurement_changes(old,new,key,c("integral","readable_total","share"))
print(cells[class=="active" & measure=="share"])
write_precise(cells,file.path(summary_dir,"background_igg.tsv"))

# 23co10.2  Check eligibility, then the signal contrast ----
# The reported conditional means require a control enrichment of at
# least 1.5 and a finite adjusted log ratio. Changing a peak boundary
# could cross the cutoff or change the sign of an admissible estimate.
cutoff <- 1.5
pair_keys <- c("assay","pair","primary","shape","anchor","cell")
a <- fread(file.path(original,"igg/snr_background_shape.tsv"))
b <- fread(file.path(revised,"igg/snr_background_shape.tsv"))
comparison <- paired_rows(a,b,pair_keys)
before <- comparison$as_read
after <- comparison$workbook
effects <- cbind(before[,..pair_keys],original_enrichment=before$e_ctrl,
                 revised_enrichment=after$e_ctrl,as_read=before$adj,workbook=after$adj)
effects[,was_used:=original_enrichment>=cutoff & is.finite(as_read)]
effects[,now_used:=revised_enrichment>=cutoff & is.finite(workbook)]
effects[,change:=workbook-as_read]
effects[,changed_sign:=sign(as_read)!=sign(workbook)]
print(effects[was_used!=now_used | changed_sign==TRUE])
print(effects[was_used & now_used,.(pairs=.N,changed=sum(change!=0),
      max_abs=max(abs(change)),signs=sum(changed_sign)),by=.(shape,anchor)])
write_precise(effects,file.path(summary_dir,"background_pairs.tsv.gz"))

# 23co10.3  Return to the reported average and competing assumptions ----
# A pair can be listed among all assays and among the primary subset.
# Keep these cohorts separate. The pure-background model in 26f uses
# only H3K27me3-only and quiet totals, irrespective of overlay status.
a <- fread(file.path(original,"igg/snr_background_shape_means.tsv"))
b <- fread(file.path(revised,"igg/snr_background_shape_means.tsv"))
means <- measurement_changes(a,b,c("cohort","assay","shape","anchor","cell"),c("mean","min","max","count"))
print(means[measure=="mean" & cohort=="primary" & cell %in% c("ov_down","ov_up") &
               anchor=="quiet" & assay=="RING1B_adult"])
write_precise(means,file.path(summary_dir,"background_means.tsv.gz"))
a <- fread(file.path(original,"pure/background_libraries.tsv.gz"))
b <- fread(file.path(revised,"pure/background_libraries.tsv.gz"))
pure <- measurement_changes(a,b,c("library","version"),c("s_D","s_U","b_pure","X","Y"))
print(pure[,.(n=.N,changed=sum(change!=0)),by=measure])
write_precise(pure,file.path(summary_dir,"background_pure.tsv"))
cat("Saved control, eligibility and signal differences in",summary_dir,"\n")
