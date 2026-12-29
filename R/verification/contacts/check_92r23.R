# Rscript verification/contacts/check_92r23.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/read_scope"
m <- "../reviews/opus_audit/coverage_matrix"
old <- function(name) readLines(file.path(m,"verify/logs",paste0(name,".log")))
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
number <- function(x) as.numeric(sub(".*=","",x))
a <- read("counts")
lines <- strsplit(grep("^COUNT",old("count_all_results"),value=TRUE),"\t")
expected <- rbindlist(lapply(lines,function(x) data.table(path=x[2],rows=number(x[3]),awk_sig=number(x[4]),
           awk_up=number(x[5]),awk_nonpos=number(x[6]),groups=sub("groups=","",x[7]))))
checks <- list(check_columns(a[family=="DPA"][,awk_nonpos:=awk_sig-awk_up],expected,
           "all standard DiffBind files",keys="path"))
log <- readLines(file.path(m,"logs/scope_checks.log"))
lines <- strsplit(grep("^DIFFBIND",log,value=TRUE),"\t")
expected <- rbindlist(lapply(lines,function(x) {
    v <- as.list(number(x[-(1:4)]))
    names(v) <- sub("=.*","",x[-(1:4)])
    cbind(panel=x[2],path=x[3],sha16=sub("sha16=","",x[4]),as.data.table(v))
}))
primary <- read("primary_reports")
primary[,`:=`(sha16=substr(sha256,1L,16L),mean_width=round(mean_width,1),
         down_over_sig=round(down_over_sig,4),down_over_rows=round(down_over_rows,4))]
checks$primary <- check_columns(primary,expected,"selected report hashes and counts",keys="panel")
lines <- strsplit(grep("^FULLPEAK_TABLE",old("mariner_fullpeak_counts"),value=TRUE),"\t")
expected <- rbindlist(lapply(lines,function(x) data.table(file=x[2],rows=number(x[3]),mean_width=number(x[4]),
        sig=number(x[5]),up=number(x[6]),down=number(x[7]),up_over_rows=number(x[8]),
        down_over_rows=number(x[9]),down_over_sig=number(x[10]))))
full <- read("full_width")
full[,file:=basename(path)]
for (k in c("mean_width","up_over_rows","down_over_rows","down_over_sig")) {
    digits <- if (k=="mean_width") 1 else 4
    set(full,j=k,value=as.numeric(sprintf(paste0("%.",digits,"f"),full[[k]])))
}
checks$width <- check_columns(full,expected,"complete appended tests",keys="file")
stopifnot(full[file=="ATAC_allATAC_diffbind_results_summit_appended_ap.txt",down_excluding_chrM]==4159)
signs <- old("sign_concordance")
lines <- strsplit(trimws(grep(" total=",signs,value=TRUE))," ")
expected <- rbindlist(lapply(lines,function(x) data.table(file=x[1],n=number(x[2]),unique3=number(x[3]))))
checks$bed <- check_columns(read("bed_totals"),expected,"BED row multiplicities",keys="file")
lines <- strsplit(grep("^CONC",signs,value=TRUE),"\t")
expected <- rbindlist(lapply(lines,function(x) {
    fields <- strsplit(x[3],"_")[[1]]
    data.table(label=x[2],direction=fields[2],set=sub("=.*","",fields[5]),n=number(x[3]))
}))
expected <- dcast(expected,label+direction~set,value.var="n")
checks$sign <- check_columns(read("sign_table")[historical==TRUE],expected,
                         "raw interval sign matches",keys=c("label","direction"))
checks$miss <- check_columns(read("p12_disagreements"),data.table(side="table_only",chrom="chr11",
                    start=100873735,end=100875692,direction="up"),"unique P12 extra")
write_comparisons(checks,"92r23.tsv")
