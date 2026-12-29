# Rscript verification/contacts/check_91g.R
source("verification/contacts/compare.R")
d <- "91_alignment/tables/overlap"
audit <- "../reviews/opus_audit/align_filters/logs"
reports <- list.files(d,"_summary.tsv$",full.names=TRUE)
a <- rbindlist(lapply(reports,fread))
# All library sizes and the 9 printed tests. The S48 half-integer size
# is explicitly rounded with the original format before checking the log.
get_numbers <- function(line) {
    m <- gregexpr("[0-9]+[.]?[0-9]*",line)
    as.numeric(regmatches(line,m)[[1]])
}
b <- list()
for (name in c("diffbind_mapq_default","countmode_p12","countmode_ring1b")) {
    lines <- grep("minQC=[0-9]+:",readLines(file.path(audit,paste0(name,".log"))),value=TRUE)
    b[[name]] <- rbindlist(lapply(lines,function(line) {
        col <- sub(" .*","",line)
        nums <- get_numbers(sub(".*minQC=","",line))
        gst <- startsWith(col,"S")
        data.table(test=paste(col,ifelse(grepl("singleEnd=TRUE",line),"reads","pairs"),nums[1],sep="_"),
              displayed_size=nums[2],median=nums[3],cv=if (gst) nums[4] else NA_real_,
              constant_fraction=nums[length(nums)-1],correlation=tail(nums,1L))
    }))
}
b <- rbindlist(b)
a[!startsWith(test,"S"),cv:=NA_real_]
for (v in c("median","cv","constant_fraction","correlation")) {
    digits <- switch(v,cv=5L,constant_fraction=4L,6L)
    set(a,j=v,value=round(a[[v]],digits))
}
stopifnot(nrow(a)==9,all(a$paired),all(a[test %in% c("S47ctrl1_pairs_15","S48mut1_pairs_15"),constant_all==sites]))
write_comparisons(list(check_columns(a,b,"summarizeOverlaps",keys="test")),"91g.tsv")
