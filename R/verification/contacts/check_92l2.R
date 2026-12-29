# Rscript verification/contacts/check_92l2.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/consensus"
u <- "../reviews/opus_audit/upstream"
read <- function(name) fread(file.path(d,paste0(name,".tsv")))
checks <- list()
x <- read("cre_peaks")
checks$cre <- check_columns(x,fread(file.path(u,"results/inline_checks_D_cre_peaks.tsv")),
          "Cre overlaps in all files",keys=c("set","file"))
copy <- fread(file.path(u,"results/inline_checks_E_copies.tsv"))
setnames(copy,c("a","b"),c("original","alternate"))
checks$copies <- check_columns(read("copies"),copy,"file identity",keys=c("original","alternate"))
logs <- readLines(file.path(u,"verify/logs/up2_static_checks.log"))
b <- strsplit(grep("[.]bed total=",logs,value=TRUE)," ")
b <- rbindlist(lapply(b,function(x) data.table(file=x[1],total=as.integer(sub(".*=","",x[2])))))
checks$size <- check_columns(x[file %in% b$file],b,"five control totals",keys="file")
b <- strsplit(grep("subtracted[.]bed [0-9]",logs,value=TRUE)," ")
b <- rbindlist(lapply(b,function(x) data.table(file=x[1],Math1cre_haplotype_block=as.integer(x[2]))))
checks$block <- check_columns(x[file %in% b$file],b,"chr8 primary peaks",keys="file")
b <- fread(text=paste(grep("^[ ]+[0-9]+ chr",logs,value=TRUE),collapse="\n"),header=FALSE,
            col.names=c("rows","chrom"))
checks$chrom <- check_columns(read("chromosomes"),b,"control ubiquitin chromosome counts",keys="chrom")
dates <- grep("^[0-9]{4}-.*[.]bed$",logs,value=TRUE)
checks$time <- check_columns(read("mask_dates"),data.table(file=basename(dates),mtime=substr(dates,1L,19L)),
                            "mask chronology",keys="file")
b <- data.table(file=paste0("K119ub_fullpeak_",c("up","down","invariant"),".bed"),
               total=c(16710,5086,19558),chr1_19=c(16560,5008,19284),aligned50=c(346,110,366))
checks$overlays <- check_columns(read("overlays"),b,"overlay starts",keys="file")
write_comparisons(checks,"92l2.tsv")
