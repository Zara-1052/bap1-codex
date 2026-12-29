# verification/chromatin/replay_26r_first.R
# Reproduce one logged exception. The second failed program is absent,
# so test the reported index-alignment failure mode independently and
# compare its missingness and all printed medians. Also check the
# unrestricted 26ad fit, 26r3 input summaries and marker changes.
# Working directory: research/R
# Rscript verification/chromatin/replay_26r_first.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
root <- "26_igg/tables"
logs <- "../reviews/opus_audit/igg_new/logs"
read <- function(folder,file) fread(file.path(root,folder,paste0(file,".tsv")),na.strings="NA")
old <- function(name) readLines(file.path(logs,paste0(name,".log")))
# The original line accessed T10.sum as a field. Attribute lookup
# returned the pandas method instead of a numeric column.
high <- read("identity","top_10kb")
s <- read("identity","characterize_summary")
s[,sum_autosomes:=as.numeric(sum_autosomes)]
pd <- reticulate::import("pandas",convert=FALSE)
scope <- reticulate::import_main(convert=FALSE)
scope$T10 <- reticulate::r_to_py(as.data.frame(high))
scope$tot <- reticulate::r_to_py(as.data.frame(s))$set_index("track")[["sum_autosomes"]]
failure <- tryCatch({
  reticulate::py_eval("T10.sum / T10.track.map(tot)")
  "unexpected success"
},python.builtin.TypeError=function(e)strsplit(conditionMessage(e),"\n",fixed=TRUE)[[1L]][1L])
cat("Logged sum-column failure reproduced as",failure,"\n")
stopifnot(failure %in% old("characterize_attempt1_failed"))

# Test the difference between named and positional input under a
# new genomic MultiIndex. The exact lost line is not available.
k <- readRDS(file.path(root,"spatial/bins10kb.rds"))
k <- k[!(chrom=="chr8" & kb10>=3000L & kb10<4300L)]
k[,mb:=kb10%/%100L]
key <- pd$MultiIndex$from_frame(reticulate::r_to_py(as.data.frame(k[,.(chrom,mb)])))
failed <- list()
for (track in c("IgGnegCtrl1","IgGnegCtrl2")) {
  density <- k[[track]]/pmax(k$readable_bp,1L)
  cap <- quantile(density[k$readable_bp>=5000],.999,names=FALSE)
  value <- pmin(density,cap)*k$readable_bp
  mistaken <- pd$Series(pd$Series(value),index=key)
  restored <- pd$Series(value,index=key)
  bad <- reticulate::py_to_r(mistaken$isna()$all())
  complete <- reticulate::py_to_r(restored$notna()$all())
  stopifnot(bad,complete,all(reticulate::py_to_r(restored$to_numpy())==value))
  failed[[track]] <- data.table(track,windows=length(value),missing_before=length(value),missing_after=0L)
}
revised <- read("bounds","mb_bound_robust")[rule=="cre"]
values <- c("minimum","q005","q01","q05")
medians <- revised[,lapply(.SD,median),.SDcols=c("n",values),by=.(variant,shape)]
old_missing <- copy(medians)
old_missing[variant!="uncapped" & shape!="territory",(values):=NA_real_]
record <- grep("IgGnegCtrl[12]|territory",old("mb_bound_robust_attempt1_nan"),value=TRUE)
printed <- list()
for (line in record) {
  v <- strsplit(trimws(line)," +")[[1L]]
  if (length(v)==7L) {
    label <- v[1L]
    v <- v[-1L]
  }
  printed[[paste(label,v[1L])]] <- data.table(variant=label,shape=v[1L],n=as.numeric(v[2L]),
     minimum=as.numeric(v[3L]),q005=as.numeric(v[4L]),q01=as.numeric(v[5L]),q05=as.numeric(v[6L]))
}
reference <- rbindlist(printed)
setorder(reference,variant,shape)
setorder(old_missing,variant,shape)
for(field in c("n",values)) {
  x <- old_missing[[field]]
  y <- reference[[field]]
  stopifnot(all(is.na(x)==is.na(y)),all(round(x,3L)==y,na.rm=TRUE))
}
write_precise(rbindlist(failed),"verification/chromatin/26_grid_index_test.tsv")
write_precise(merge(old_missing,medians,by=c("variant","shape","n"),suffixes=c("_initial","_revised")),
              "verification/chromatin/26_missing_medians.tsv")
cat("Reproduced documented alignment failure mode on real grid. All 12 reported rows agree.\n")

fit <- read("spatial","mb_bchange_fit")[subset=="all"]
lines <- old("mb_analysis_run1_exactfit_unrestricted")
start <- grep("^exact b-change fit",lines)
for (i in 1:2) {
  v <- strsplit(trimws(lines[start+1L+i])," +")[[1L]]
  x <- as.numeric(fit[background==v[1L],.(b_ctrl,b_mut,R2,b_ctrl_max_allowed,spline_R2_upper,n)])
  stopifnot(all(round(x,4L)==as.numeric(v[-1L])))
}
candidate <- read("identity","alignment_candidates")
stopifnot(all(candidate$configuration_length==42L),
      all(sort(candidate[CDH1 & merged,concordant])==c(7458761,7767851)))
print(candidate[,.(file,concordant,overall_percent)])
cat("Unrestricted fit and two possible historical concordance counts agree.\n")
