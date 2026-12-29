# Rscript verification/contacts/check_92q6.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/markers"
u <- "../reviews/opus_audit/provenance/verify/logs"
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
checks <- list()
log <- readLines(file.path(u,"dates_check.log"))
lines <- strsplit(grep("^[-r]+.*bowtie2",log,value=TRUE)," +")
expected <- rbindlist(lapply(lines,function(v)
    data.table(log=tail(v,1),mtime=paste(v[6],v[7]))))
checks$dates <- check_columns(head(read("first_bap1"),5)[,mtime:=substr(mtime,1,16)],expected,
                       "Bap1 log times",keys="log")
paths <- read("chronology")
checks$timeline <- check_columns(paths[,.(available,bytes,mtime=as.character(mtime_utc),first=as.character(earliest_collection))],
         data.table(available=c(TRUE,TRUE,TRUE,FALSE),bytes=c(47625824,35781865,47625824,NA),
                mtime=c("2023-02-02 21:41:08","2023-02-02 21:41:11","2023-04-25 23:33:46",NA),
                first="2023-08-15"),"earliest sample and file times")
stopifnot(paths$md5[1]==paths$md5[3])
x <- read("igg_candidates")
checks$depth <- check_columns(x[,.(million_pairs=round(concordant/1e6,2),aligned=round(aligned_pair_equivalents/1e6,2))],
                    data.table(million_pairs=c(7.46,7.77),aligned=c(8.99,9.14)),"candidate library depths")
x <- read("july_pairing")
x[,index:=as.integer(sub("^240725-index-([0-9]+)-.*","\\1",file))]
checks$sample <- check_columns(x[(public_name=="H2AK119ubLateCtrl3" & index==1) |
                    (public_name=="H2AK119ubLateCtrl4" & index==3) | index %in% c(13L,15L),
                   .(public_name,index,ratio=round(lab_over_public,3))],
          data.table(public_name=c("H2AK119ubLateCtrl3","H2AK119ubLateCtrl4",rep("H3K4me3Ctrl2",2)),
             index=c(1,3,13,15),ratio=c(.989,.982,.887,.988)),"lab/public ratios",keys=c("public_name","index"))
checks$me3 <- check_columns(x[index %in% c(9,11),.(index,input)],
         data.table(index=c(9,11),input=c(24554433,27458807)),"alternative H3K27me3 logs",keys="index")
checks$z <- check_columns(read("z_pairing")[,.(replicate,paired_inputs)],data.table(replicate=c(1,5),
                paired_inputs=c(24796593,21031424)),"alignment records over two",keys="replicate")
x <- read("overlap_ratios")
checks$effect <- check_columns(x[filter=="q30u" & assay=="H2AK119ubLate",
            .(minimum=round(min(flank_ratio),2),maximum=round(max(flank_ratio),2)),by=group],
       data.table(group=c("flagged","other_ctrl","mut"),minimum=c(.5,.79,.08),maximum=c(.5,1.57,.58)),
       "overlapping fragment ratio ranges",keys="group")
x <- read("coverage_pairs")
expected <- data.table(region=rep(c("deleted","left","right"),2),replicate=rep(c(1,5),each=3),
          all=c(14,92,23,0,91,22),q30=c(14,85,19,0,82,22))
x[,replicate:=as.integer(sub(".*ctrl_([15])_late.*","\\1",bam))]
for (i in 0:1) checks[[paste0("offset",i)]] <- check_columns(x[added_to_start==i],expected,
         paste("ctrl1 and ctrl5 start offset",i),keys=c("replicate","region"))
write_comparisons(checks,"92q6.tsv")
