source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("shared/measurements.R")
out <- "29_polycomb/tables/prediction"
np <- reticulate::import("numpy",convert=FALSE)
# Q2 and Spearman use all predictions, and chromosome errors retain
# double precision. Bound Cholesky/summation differences by 2e-11.
# The source printed the site traces to seven significant digits.
# Its per-chromosome target-only sums were calculated in binary32.
# Recover those sums with the same elementary accumulation precision
# and ordering, retaining the R double version for comparison.
f32_sum <- function(x) as.numeric(reticulate::py_to_r(np$sum(np$array(x,dtype="float32"))))
stored_terms <- function(traces,target) {
  y <- traces[[target]]
  center <- float32(f32_sum(y)/length(y))
  data.table(chrom=traces$chrom,response=y)[,.(outcome=target,
      sst=f32_sum(float32(float32(response-center)^2)),sum=f32_sum(response),ss=f32_sum(float32(response^2))),by=chrom]
}
compare_fit <- function(kind,study,first=FALSE) {
  label <- paste(study,"active",kind,sep="_")
  fit <- readRDS(file.path(out,kind,"recorded",paste0(study,".rds")))
  if (first) {
    label <- paste0("screen_first/",label)
    extra <- readRDS(file.path(out,kind,"historical_only.rds"))
    fit$scores <- rbind(fit$scores,extra$scores)
    fit$by_chrom <- rbind(fit$by_chrom,extra$by_chrom)
    additional <- setdiff(names(extra$traces),names(fit$traces))
    stopifnot(identical(fit$traces$landmark,extra$traces$landmark))
    fit$traces <- cbind(fit$traces,extra$traces[,..additional])
  }
  key <- paste0("29d34_",gsub("/","_",label))
  compare_tables(paste0(key,"_scores"),fit$scores,old(paste0(label,".tsv")),
       c("model","outcome"),c("q2","rho","mae"),atol=2e-11,
       thresholds=list(q2=0,rho=0))
  x <- copy(fit$by_chrom)
  y <- old(paste0(label,"_chrom.tsv"))
  compare_tables(paste0(key,"_sse"),x[,.(model,outcome,chrom,n,sse)],y[,.(model,outcome,chrom,n,sse)],
     c("model","outcome","chrom"),"sse",atol=2e-11,rtol=2e-12)
  target <- rbindlist(lapply(unique(x$outcome),function(k) stored_terms(fit$traces,k)))
  double <- unique(x[,.(chrom,outcome,sst,sum,ss)])
  stopifnot(nrow(double)==nrow(target))
  paired <- merge(double,target,by=c("chrom","outcome"),suffixes=c("_double","_binary32"))
  cat(key,"double vs binary32 max gaps",max(abs(paired$sst_double-paired$sst_binary32)),
      max(abs(paired$sum_double-paired$sum_binary32)),max(abs(paired$ss_double-paired$ss_binary32)),"\n")
  write_precise(paired,file.path("verification/chromatin/fields",paste0(key,"_target_precision.tsv")))
  repeated <- target[y[,.(model,chrom,outcome)],on=c("chrom","outcome")]
  exported <- y[,.(model,chrom,outcome,sst=float32(sst),sum=float32(sum),ss=float32(ss))]
  compare_tables(paste0(key,"_binary32"),repeated,exported,c("model","outcome","chrom"))
  traces <- old(paste0(label,"_traces.tsv.gz"))
  stopifnot(identical(fit$traces$landmark,traces$landmark))
  compare_printed(paste0(key,"_traces"),fit$traces,traces,"landmark","%.7g",setdiff(names(traces),c("chrom","landmark")))
}
for (kind in strsplit(Sys.getenv("BAP1_FORECAST_TYPES","ridge,tree"),",",fixed=TRUE)[[1L]]) {
  for (study in c("training","holdout")) compare_fit(kind,study)
  if (kind=="ridge") compare_fit(kind,"training",TRUE)
}
