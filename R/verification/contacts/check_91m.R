# Rscript verification/contacts/check_91m.R
source("verification/contacts/compare.R")
d <- "91_alignment/tables"
log <- readLines("../reviews/opus_audit/align_filters/verify/logs/inline_checks.log")
expected <- rbindlist(lapply(strsplit(grep(": rows ",log,value=TRUE)," "),function(x)
    data.table(analysis=sub(":$","",x[1]),rows=as.integer(x[3]),calls=as.integer(x[5]),
               up=as.integer(x[7]),down=as.integer(x[9]))))
sites <- fread(file.path(d,"archived_sites.tsv.gz"))
counts <- fread(file.path(d,"archived_calls.tsv"))
block <- fread(file.path(d,"archive_chr8.tsv"))
check <- list(check_columns(counts,expected,"six archived call sets",keys="analysis"),
              check_columns(block[,.(sites=.N,calls=sum(called),up=sum(called & Fold>0))],
                     data.table(sites=133L,calls=44L,up=43L),"MeCP2 partial overlaps"))
stopifnot(!anyDuplicated(sites,by=c("analysis","source_row")),all(counts$zero==0),all(counts$unknown_q==0))
write_comparisons(check,"91m.tsv")
