# Rscript verification/contacts/check_91h3.R
source("verification/contacts/compare.R")
out <- "91_alignment/tables"
ref <- "../reviews/opus_audit/align_filters/verify"
pkg <- read.delim(file.path(out,"package_counting.tsv"),quote='"',stringsAsFactors=FALSE)
# Compare installed function source to the frozen dump, excluding bytecode
# addresses and the report headings. These are evidence of option defaults.
old <- unlist(lapply(file.path(ref,"results",c("dba_count_src.txt","diffbind_internal_src.txt")),readLines))
normalize <- function(x) {
    x <- trimws(x)
    x[nzchar(x) & !grepl("^<bytecode:|^#####|^DiffBind [0-9]",x)]
}
checks <- list(check_columns(data.table(line=normalize(pkg$code)),data.table(line=normalize(old)),"DiffBind source"))
lab <- fread(file.path(out,"lab_counting.tsv"))
lines <- grep("^/data2.*[.]R:",readLines(file.path(ref,"logs/dump_diffbind_source.log")),value=TRUE)
keys <- sub("^.*/DPA/","",lines)
checks$lab <- check_columns(data.table(hit=sort(paste(lab$script,lab$line,lab$code,sep=":"))),
                data.table(hit=sort(keys)),"DPA overrides")
m <- fread(file.path(out,"counting_mode.tsv"))
counts <- m[,.(tables=.N),by=.(evidence,revised)]
checks$modes <- check_columns(counts,data.table(evidence=c("full sheet","two columns","parity only","parity only"),
      revised=c("reads","reads","reads","pairs"),tables=c(2,3,8,18)),"verifier tally",keys=c("evidence","revised"))
write_comparisons(checks,"91h3.tsv")
