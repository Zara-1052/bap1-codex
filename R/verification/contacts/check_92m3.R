# Rscript verification/contacts/check_92m3.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/consensus"
ref <- "../reviews/opus_audit/upstream/verify/logs"
x <- fread(file.path(p,"union_results.tsv"))
checks <- list()
for (tag in c("ub_union_check","ub_union_check_run1")) {
    lines <- readLines(file.path(ref,paste0(tag,".log")))
    estimates <- fread(text=paste(grep("^[0-9]+\t[0-9]+",lines,value=TRUE),collapse="\n"),
                   header=FALSE,col.names=c("intersection","union","jaccard","intersections"))
    a <- x[,.(intersection,union,jaccard=signif(jaccard,6),intersections)]
    checks[[tag]] <- check_columns(a,estimates,paste(tag,"Jaccards"))
    checks[[paste0(tag,"_rows")]] <- check_columns(x,data.table(libraries=c(2,6),
       rows=c(33432,46888),target=33265),paste(tag,"per-set sizes"),keys="libraries")
    checks[[paste0(tag,"_two")]] <- check_columns(x[libraries==2L],data.table(exact=33265,near=33265,
           missing=167,in_cre=136),paste(tag,"missing intervals"))
}
write_comparisons(checks,"92m3.tsv")
