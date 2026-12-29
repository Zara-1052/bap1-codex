# Rscript verification/chromatin/check_24_identity.R from research/R.
# Exact winners and dates. Double Pearson reductions over >1.2 million
# bins allow a 5e-11 absolute summation tolerance.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables"
ref <- "../reviews/opus_audit/code_main/results"
candidate <- fread(file.path(out,"track_identity_chr19.tsv"))
compare_tables("24a_identity",candidate,file.path(ref,"track_identity_chr19.tsv"),
               "track",c("r_best","r_second","r_assumed"),atol=5e-11)
matrix <- fread(file.path(ref,"track_identity_chr19_matrix.tsv"),na.strings=c("NA",""))
setnames(matrix,1L,"track")
compare_tables("24a_matrix",file.path(out,"track_identity_chr19_matrix.tsv"),matrix,
               "track",setdiff(names(matrix),c("track","mark")),atol=5e-11)
earlier <- fread(file.path(out,"historical/p99_other_marks.tsv"))[mark!="ATAC"]
revised <- fread(file.path(out,"p99_other_marks.tsv"))[mark!="ATAC"]
x <- merge(candidate,earlier,by=c("mark","track"))
y <- merge(candidate,revised,by=c("mark","track"))
stopifnot(nrow(x)==nrow(candidate),nrow(y)==nrow(candidate),all(x$assumed_public==x$public_name),
          all(y$best_public==y$public_name),all(x$date==x$assumed_date),all(y$date==y$best_date))
print(y[matches_assumption==FALSE,.(track,assumed_public,public_name,assumed_date,best_date,r_best,r_assumed)])
cat("All upper-percentile and coverage assignments agree with the respective versions\n")
