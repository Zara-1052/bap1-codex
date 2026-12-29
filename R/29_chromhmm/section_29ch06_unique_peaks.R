# 29_chromhmm/section_29ch06_unique_peaks.R
# Which peaks distinguish age, genotype or strain in the state comparison?
# Unit    one peak in the first data set relative to every peak in the second
# Inputs  29ch05 wild-type cerebellum and Bap1-colony peak lists
# Outputs exclusion pairs, exact shared-base counts and selected peak identities
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch06_unique_peaks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("shared/intervals.R")
dest <- file.path(out,"peaks")
source_rows <- fread(file.path(dest,"source_rows.tsv.gz"))
peaks <- split(source_rows[included==TRUE],by="peakset",keep.by=FALSE)

# 29ch06.1  Separate age-specific wild-type peaks ----
# A 1 bp overlap removes the entire query peak. This precedes
# assignment to 200 bp bins. Check one age pair in both directions.
p94 <- peaks[["WT_P94_H3K4me1(Late1)"]]
p12 <- peaks[["WT_P12_H3K4me1(Early1)"]]
joint <- GenomicRanges::findOverlaps(as_bed_ranges(p94),as_bed_ranges(p12))
adult_hits <- tabulate(S4Vectors::queryHits(joint),nbins=nrow(p94))
early_hits <- tabulate(S4Vectors::subjectHits(joint),nbins=nrow(p12))
cat("Unshared H3K4me1 peaks at P94 and P12",sum(adult_hits==0L),sum(early_hits==0L),"\n")
print(head(p94[adult_hits==0L]))
print(head(p12[early_hits==0L]))

# 29ch06.2  Specify each directional question before counting hits ----
# The laboratory control panel and the wild-type age reference
# differ in strain, cohort, replicate selection and peak calling.
# An unshared peak cannot distinguish those causes.
wt_marks <- c("H3K27ac","H3K27me3","H3K4me1","H3K4me3")
wt_ids <- c(2L,1L,1L,2L)
wt_late <- paste0("WT_P94_",wt_marks,"(Late",wt_ids,")")
wt_early <- paste0("WT_P12_",wt_marks,"(Early",wt_ids,")")
adult <- c("H2AK119ub","H3K27ac","H3K27me3","H3K4me3","ATAC")
both <- adult[1:3]
strain <- c(1,2,4)
paired <- function(a,b,label_a,label_b,basis) {
  rbind(data.table(query=a,other=b,selection=label_a,basis=basis),
        data.table(query=b,other=a,selection=label_b,basis=basis))
}
pairs <- rbind(
  paired(wt_late,wt_early,paste0("WT_lateonly_",wt_marks),paste0("WT_earlyonly_",wt_marks),"WT age"),
  paired(paste0("Bap1ad_ctrl_",adult),paste0("Bap1ad_mut_",adult),
         paste0("Bap1ad_ctrlonly_",adult),paste0("Bap1ad_mutonly_",adult),"adult genotype"),
  paired(paste0("Bap1ad_ctrl_",both),paste0("Bap1P12_ctrl_",both),
         paste0("Bap1ctrl_adultonly_",both),paste0("Bap1ctrl_P12only_",both),"control age"),
  paired(wt_late[strain],paste0("Bap1ad_ctrl_",wt_marks[strain]),
         paste0("WTonly_vs_Bap1ctrl_",wt_marks[strain]),
         paste0("Bap1ctrlonly_vs_WT_",wt_marks[strain]),"WT versus control"))
stopifnot(all(c(pairs$query,pairs$other) %in% names(peaks)),!anyDuplicated(pairs$selection))
write_precise(pairs,file.path(dest,"paired_sets.tsv"))

# 29ch06.3  Count opposite-set hits before dropping any row ----
# Save the opposite set, query row and exact number of overlaps.
# Other contigs in the input cannot affect hits on autosomes or X.
membership <- list()
for (i in seq_len(nrow(pairs))) {
  pair <- pairs[i]
  a <- as_bed_ranges(peaks[[pair$query]])
  b <- as_bed_ranges(peaks[[pair$other]])
  present <- GenomicRanges::countOverlaps(a,b)
  membership[[pair$selection]] <- data.table(source_row=peaks[[pair$query]]$source_row,
      overlaps=present,exclusive=present==0L)
}
selected <- rbindlist(membership,idcol="selection")
print(selected[,.(all=.N,exclusive=sum(exclusive)),by=selection])
write_precise(selected,file.path(dest,"selection.tsv.gz"))
cat("Saved selections and their alternatives in",dest,"\n")
