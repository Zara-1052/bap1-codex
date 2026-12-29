# verification/chromatin/check_28l.R
# Exact peak and drawing identities, count columns, coordinates and
# threshold decisions. Allow 1e-12 absolute for decimal parsing and
# logarithms, plus 1e-14 relative on large abundance values. Check
# each separately reported summary at its printed decimal precision.
# Working directory: research/R
# Rscript verification/chromatin/check_28l.R

source("verification/chromatin/compare_tables.R")
root <- "28_specificity/tables/local/probe"
archive <- "../investigations/ub_composition/specific"
scratch <- Sys.getenv("BAP1_OPUS_WINDOW_DATA","/data2/codex/work/scratch/opus/specific")
lines <- readLines(file.path(archive,"logs/probe_null_windows.log"))
read <- function(s) fread(file.path(root,s),na.strings=c("NA",""))
n <- read("quiet_windows.tsv.gz")
original <- fread(file.path(scratch,"probe_null_windows.tsv.gz"),na.strings=c("NA",""))
old <- names(original)
keep <- c("peak","draw")
fields <- grep("^off_|^T$|^A$|^B$|^H$|^f_|^qfrac$",old,value=TRUE)
compare_tables("28_probe",n[,..old],original,keep,fields,1e-12,1e-14,
      thresholds=list(T=10,A=0,B=0,f_up=0,f_down=0))
# Rebuild all and changed-site-excluded group selections directly
# from the probe output to check inclusion at the quantile boundaries.
pop <- list(all=original,without_changed=original[f_up==0 & f_down==0])
sets <- rbindlist(lapply(names(pop),function(label) {
  a <- pop[[label]]
  data.table(population=label,peak=a$peak,draw=a$draw,
    loss=a$A<=quantile(a$A,.05),gain=a$A>=quantile(a$A,.95))
}))
compare_tables("28_probe_membership",read("quiet_groups.tsv.gz")[population!="without_tested"],
     sets,c("population","peak","draw"))
token <- function(i) strsplit(trimws(lines[i])," +")[[1L]]
ranks <- read("rank_correlations.tsv")
for (j in 1:5) {
  row <- token(j+2L)
  stopifnot(ranks$measure[j]==row[1L],
            round(ranks$spearman_B[j],3L)==as.numeric(row[6L]),round(ranks$spearman_A[j],3L)==as.numeric(tail(row,1L)))
}
tails <- read("quiet_tails.tsv")
stopifnot(round(tails[1L,all_AB],3L)==as.numeric(tail(token(1L),1L)),
     round(tails[3L,any_up],3L)==as.numeric(token(2L)[5L]),
     round(tails[3L,any_down],3L)==as.numeric(token(2L)[7L]))
for (j in 1:3) {
  row <- token(j+7L)
  d <- tails[j]
  stopifnot(d$group==row[1L],d$n==as.numeric(row[2L]),round(d$B,3L)==as.numeric(row[5L]),
      round(d$any_up,3L)==as.numeric(row[7L]),round(d$any_down,3L)==as.numeric(row[9L]),
      round(d$genic,3L)==as.numeric(row[11L]),round(d$qfrac,3L)==as.numeric(row[13L]),
      round(d$T_median,1L)==as.numeric(row[16L]))
}
m <- token(11L)
stopifnot(tails[6L,n]==as.numeric(m[4L]),round(tails[4L,B],3L)==as.numeric(m[7L]),
          round(tails[5L,B],3L)==as.numeric(m[9L]),round(tails[6L,all_AB],3L)==as.numeric(m[11L]))
chrom <- read("chromosome.tsv")
chrom[,mean:=round(mean,3)]
expected <- data.table(chrom=token(12L)[-1L],mean=as.numeric(token(13L)[-1L]),size=as.numeric(token(14L)[-1L]))
compare_tables("28_probe_chromosome",chrom,expected,"chrom")
mb <- read("spatial_agreement.tsv")
stopifnot(mb$n==as.numeric(token(15L)[6L]),round(mb$correlation,3L)==as.numeric(tail(token(15L),1L)))
# The printed DataFrame omits repeated chromosome labels on adjacent rows.
prior <- ""
items <- list()
for (j in which(grepl("^(chr[0-9]+| +[0-9]+) +[0-9.-]+ +[0-9.-]+ ",lines))) {
  entry <- token(j)
  if (startsWith(entry[1L],"chr")) {
    prior <- entry[1L]
    entry <- entry[-1L]
  }
  items[[as.character(j)]] <- data.table(chrom=prior,mb=as.integer(entry[1L]),A=as.numeric(entry[2L]),
                                B=as.numeric(entry[3L]),k=as.integer(entry[4L]),AB=as.numeric(entry[5L]))
}
printed <- rbindlist(items)
extreme <- read("extremes.tsv")
stopifnot(nrow(printed)==24L,all(extreme$eligible),identical(printed$chrom,extreme$chrom),
          identical(printed$mb,extreme$mb))
extreme[,c("A","B","AB"):=lapply(.SD,round,digits=3L),.SDcols=c("A","B","AB")]
compare_tables("28_probe_extreme",extreme[,!"eligible"],printed,c("chrom","mb"))
cat("Every probe summary agrees at printed precision, including 24 ordered extremes.\n")
