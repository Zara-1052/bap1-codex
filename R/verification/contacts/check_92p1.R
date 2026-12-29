# Rscript verification/contacts/check_92p1.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/markers"
u <- "../reviews/opus_audit/provenance"
general <- fread(file.path(p,"midpoints.tsv"))
reported <- fread(file.path(u,"results/fragment_footprint.tsv"))
deletion <- fread(file.path(u,"results/bap1_deletion_fragments.tsv"))
independent <- fread(file.path(u,"verify/results/v2_footprint.tsv"))
checks <- list()
key <- c("srr","public_name")
# Recreate the decimal exports, keeping all integer evidence exact.
x <- dcast(general,srr+public_name+collection_date+sex~filter,value.var=c("fp","bg","ratio"))
x[,`:=`(ratio_all=round(ratio_all,2),ratio_q30u=round(ratio_q30u,2))]
checks$midpoint <- check_columns(x,reported,"midpoint local background",keys=key)
checks$deletion <- check_columns(general[filter=="q30u",ratio:=round(deletion,3)][filter=="q30u"],
       deletion,"midpoint deleted region",keys=key)
a <- fread(file.path(p,"overlaps.tsv"))
x <- a[,.(srr,public_name,date=collection_date,filter,fp=fp_overlap,bg=bg_overlap,
       footprint=round(overlap_ratio,1),footprint_auditor_def=round(ratio,2),bap1_del,bap1_flank)]
y <- dcast(x,srr+public_name+date~filter,value.var=setdiff(names(x),c(key,"date","filter")))
checks$overlap <- check_columns(y,independent,"overlap and chromosome background",keys=key)
write_comparisons(checks,"92p1.tsv")
