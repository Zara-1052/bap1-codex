# Rscript verification/contacts/check_91a.R
source("verification/contacts/compare.R")
base <- "../reviews/opus_audit/align_filters"
out <- "91_alignment/tables"
new <- fread(file.path(out,"libraries.tsv"),colClasses="character")
prior <- fread(file.path(base,"code/libraries.tsv"),colClasses="character")
checks <- list(check_columns(new,prior,"all assignments",keys="lib",fields=c("mark","genotype","pair","kind")))
archived <- fread(file.path(base,"code/public_count_jobs.txt"),header=FALSE,col.names=c("path","lib","kind"))
checks$public <- check_columns(new[kind=="public"],archived,"public source and order")
old <- fread(file.path(base,"code/extract_jobs.txt"),header=FALSE,col.names=c("path","lib"))
# The first test library was written separately, then omitted from the
# remaining jobs file. Its identity is preserved in extract_test.log.
test <- grep("^/data2",readLines(file.path(base,"logs/extract_test.log")),value=TRUE)
old <- rbind(old,data.table(path=strsplit(test,"\t")[[1]][1],lib="RING1B_260430_9_ctrl"))
checks$lab <- check_columns(new[kind=="lab"],old,"laboratory sample paths",keys="lib")
current <- fread(file.path(out,"model_columns.tsv"),colClasses="character")
for (r in unique(current$run)) {
    orig <- fread(file.path(base,"code/runs",paste0(r,".tsv")),colClasses="character")
    orig[,lib:=ifelse(kind=="lab",sub("[.]parquet$","",basename(parquet)),column)]
    checks[[r]] <- check_columns(current[run==r],orig,r,fields=c("lib","column","kind","condition","pair"))
}
# Site coordinates from the source count and BED inputs. The intermediate
# scratch union is absent, so test the assigned calls again in 91g.
truth <- fread(file.path(base,"results/library_qc.tsv"),colClasses="character")
checks$used <- check_columns(new,truth,"libraries that reached QC",keys="lib",fields=c("mark","genotype","pair"))
write_comparisons(checks,"91a.tsv")
