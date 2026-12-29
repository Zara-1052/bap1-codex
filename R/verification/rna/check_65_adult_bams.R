# Rscript verification/rna/check_65_adult_bams.R (mariner_env).
source("verification/rna/adult_histone_checks.R")
# 1. Exact draw order and each height, versus the unrounded
# coverage_matrix source replay. Include both possible insert classes.
d <- read_adult("bam_heights.tsv")
ref <- read_adult("sample.tsv",file.path(replay,"direct_bams"))
check(d[names(ref)],ref,"full-peak original draws")
d <- read_adult("bam_summary.tsv")
txt <- readLines(file.path(cm,"logs/seacr_class_test.log"))
lines <- strsplit(grep("^SEACR_CLASS",txt,value=TRUE),"\t")
log <- as.data.frame(do.call(rbind,lapply(lines,function(z) sub("^[^=]*=","",z[2:8]))))
names(log) <- names(d)
check(round65(d,c("median_ratio_all","median_ratio_lt120"),3),log,"full-peak logged results")

# 2. New seed, new peak window, and another positive-TLEN test.
s <- read_adult("calibration_peaks.tsv")
r <- read_adult("calibration_sample.tsv.gz",file.path(replay,"checks"))
check(s[names(r)],r,"all P12 draws")
s <- read_adult("calibration_height.tsv")
r <- read_adult("calibration_max.tsv.gz",file.path(replay,"checks"))
for (i in 1:2) {
  x <- s[c("rs","re")]
  x$pairs <- s[[c("pairs","small_pairs")[i]]]
  x$maximum <- s[[c("all","lt120")[i]]]
  check(x,r[seq(i,nrow(r),by=2),],paste("P12 region and coverage",i))
}
check(read_adult("calibration_summary.tsv"),read_adult("calibration.tsv",audit),"P12 recheck")

# 3. Independent read-one tests, all positions and end definitions.
for (key in c("seacr_class_verify","seacr_3col_boundaries")) {
  ref <- read_adult(paste0(key,".tsv.gz"),file.path(replay,"verify_bams"))
  height <- key=="seacr_class_verify"
  x <- read_adult(if (height) "read_one_rows.tsv" else "boundary_rows.tsv")
  id <- c(if (height) c("sheet","sid") else "library","draw","variant")
  check(x[names(ref)],ref,key,key=id)
}
log <- readLines(file.path(cm,"verify/logs/seacr_class_verify.log"))
log <- strsplit(grep("^SEACR_VERIFY",log,value=TRUE),"\t")
values <- do.call(rbind,lapply(log,function(z) {
  d <- do.call(rbind,strsplit(z[5:7],":max=|,auc=|,maxregion="))
  data.frame(sheet=z[2],sid=z[3],variant=d[,1],n=sub("peaks_tested=","",z[4]),
             max=d[,2],auc=d[,3],maxregion=d[,4])
}))
x <- read_adult("read_one_summary.tsv")
check(x[names(values)],values,"read-one published tallies")
log <- readLines(file.path(cm,"verify/logs/seacr_3col_boundaries.log"))
log <- strsplit(grep("^BOUNDARY",log,value=TRUE),"\t")
values <- do.call(rbind,lapply(log,function(z)
  data.frame(library=z[2],columns=sub("ncol=","",z[3]),n=sub("peaks=","",z[4]),
             variant=sub("=.*","",z[5:7]),hits=sub(".*=","",z[5:7]))))
x <- read_adult("boundary_summary.tsv")
check(x[names(values)],values,"published boundary results",key=c("library","variant"))
evidence("bams")
