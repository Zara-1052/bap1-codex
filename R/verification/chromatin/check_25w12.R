source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
# Both call tables were written from this same package version to
# 15 significant digits. Allow 6e-15 relative error for decimal
# rounding plus conversion, with exact thresholds and no absolute
# slack even for small probabilities.
old <- take(diffbind,"repro_3rep_report.tsv")
current <- take(out,"lab_call.tsv.gz")
key <- c("seqnames","start","end")
continuous <- c("Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR")
compare_tables("25w1_order",current[,..key],old[,..key],key)
stopifnot(identical(as.data.frame(current[,..key]),as.data.frame(old[,..key])))
call_check <- function(label,now,then)
  compare_tables(label,now,then,key,continuous,rtol=6e-15,
                 thresholds=list(Fold=0,FDR=.05))
call_check("25w1_report",current,old)
lab_name <- "260929_adult_Ring1B_3rep"
call_check("25w1_lab",current,take(lab,lab_name,paste0(lab_name,"_diffbind_results.txt")))
lab_ap <- take(lab,lab_name,paste0(lab_name,"_diffbind_results_ap.txt"))
setnames(lab_ap,c("Peak_Chr","Peak_Start","Peak_End"),key)
stopifnot(identical(full_key(lab_ap$seqnames,lab_ap$start,lab_ap$end),
                    full_key(current$seqnames,current$start,current$end)))
call_check("25w1_lab_ap",current,lab_ap[,names(current),with=FALSE])
cat("Maximum absolute difference in log10 FDR",
    max(abs(log10(lab_ap$FDR)-log10(current$FDR))),"\n")
fit <- readRDS(file.path(out,"primary.rds"))
stopifnot(nrow(fit$consensus)==17558L,all(fit$normalization$lib.sizes==
  c(39987092,44265360,39202826,29562672,48043756,21816622)),fit$normalization$filter.value==1)
r <- readRDS(file.path(out,"recount.rds"))
compare_tables("25w2_raw",take(out,"read_counts.tsv.gz"),read_effects(file.path(diffbind,"counts3rep_raw_diffbind.tsv")),"peak")
compare_tables("25w2_fragments",take(out,"fragment_counts.tsv.gz"),
               read_effects(file.path(diffbind,"counts8_raw_on_3rep_consensus.tsv")),"peak")
compare_tables("25w2_sizes",take(out,"fragment_depth.tsv"),take(diffbind,"counts8_libsizes.tsv"),"ID")
fractional <- take(out,"normalized_scores.tsv.gz")
for (name in c("counts8_on_3rep_consensus.tsv","counts8_normalized_scores_not_raw.tsv")) {
  template <- take(if (grepl("not_raw",name)) superseded else diffbind,name)
  template[,peak:=full_key(CHR,START,END)]
  template[,c("CHR","START","END"):=NULL]
  compare_tables(paste0("25w2_",sub(".tsv","",name,fixed=TRUE)),fractional,template,
                 "peak",r$depth$ID,rtol=6e-15)
}
stopifnot(identical(r$primary$spelling,take(diffbind,"counts3rep_raw_diffbind.tsv")$key),
          identical(r$fragment$spelling,take(diffbind,"counts8_raw_on_3rep_consensus.tsv")$key),
          sum(!is.na(r$literal_match))==17174L,sum(!is.na(r$coordinate_match))==17175L)
read <- r$primary$matrix
fragment <- r$fragment$matrix[r$literal_match,colnames(read)]
historical <- data.table(id=colnames(read),equal=colSums(read==fragment,na.rm=TRUE),
                         maximum=apply(abs(read-fragment),2,max,na.rm=TRUE))
print(historical)
stopifnot(all(historical$equal==c(2,4,3,1,2,1)),all(historical$maximum==c(71307,80769,104411,55240,91555,16477)))
ratio <- read[,"ctrl1"]/fragment[,"ctrl1"]
q <- quantile(ratio,c(0,.01,.25,.5,.75,.99,1),na.rm=TRUE)
print(q)
stopifnot(identical(sprintf("%.6f",q),c("1.333333","1.915703","1.990506","2.000000","2.000000","2.016068","Inf")))
coords <- tstrsplit(r$primary$peak," ",fixed=TRUE)
shifted <- full_key(coords[[1]],as.integer(coords[[2]])-1L,coords[[3]])
stopifnot(!any(shifted %in% r$fragment$peak),r$config$mapQCth==15L)
cat("Original text match, documented one-base shift check, and integer join all reproduced.\n")
