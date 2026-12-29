# Rscript verification/contacts/check_91k12.R
source("verification/contacts/compare.R")
root <- "../reviews/opus_audit/align_filters/verify/results"
d <- "91_alignment/tables"
a <- fread(file.path(d,"ring_duplicates.tsv"))
for (f in c("dup_in","dup_out","dup_all","frip_chrom")) set(a,j=f,value=round(a[[f]],4))
checks <- list(check_columns(a,fread(file.path(root,"ring1b_dup_in_out_peaks_chr19.tsv")),
              "chr19 fractions",keys="lib"))
files <- list.files(file.path(d,"markdup"),"markdup_stats[.]txt$")
stopifnot(length(files)==6L)
read_stats <- function(path) {
    rows <- readLines(path)[-1]
    rows <- rows[nzchar(rows)]
    data.table(statistic=sub(": .*","",rows),value=as.numeric(sub(".*: ","",rows)))
}
for (f in files) {
    checks[[f]] <- check_columns(read_stats(file.path(d,"markdup",f)),
                     read_stats(file.path(root,"markdup",f)),f,keys="statistic")
}
lines <- readLines(file.path(dirname(root),"logs/inline_checks.log"))
removed <- strsplit(gsub("[()]","",grep("bam removed ",lines,value=TRUE))," ")
estimated <- strsplit(grep("ESTIMATED_LIBRARY_SIZE:",lines,value=TRUE),": *")
reference <- rbindlist(lapply(seq_along(removed),function(i) {
    x <- removed[[i]]
    stopifnot(sub("[.]bam$",".markdup_stats.txt",x[1])==estimated[[i]][1])
    data.table(file=x[1],before=as.numeric(x[5]),after=as.numeric(x[7]),fraction_removed=as.numeric(x[3]),
               estimated=as.numeric(estimated[[i]][3]))
}))
record <- rbindlist(lapply(list.files(file.path(d,"markdup"),"[.]tsv$",full.names=TRUE),fread))
record[,fraction_removed:=round(fraction_removed,4)]
checks$loss <- check_columns(record,reference,"removed fractions and estimated sizes",keys="file")
write_comparisons(checks,"91k12.tsv")
