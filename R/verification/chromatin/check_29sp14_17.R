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
out <- "29_specificity/tables"
replay <- Sys.getenv("BAP1_SPECIFIC_REPLAY")
# Check exact support and individual selected rows before comparing
# effects. Allow 1e-9 + 1e-10 relative after the logistic solver.
keys <- list(rank=c("mark","half","mode"),components=c("mark","half","method","scope"),
     holdout_bounds=c("gt","half","panel","quantile","pick","target"),
     holdout_means=c("gt","half","panel","quantile","target"))
for (part in names(keys)) {
  file <- paste0("specificity_",part,if (part=="holdout_bounds") ".tsv.gz" else ".tsv")
  y <- old(file)
  x <- new(file)
  fixed <- if (part=="holdout_means") keys[[part]] else
           c(keys[[part]],"n","chroms","high_n","low_n","n_negative_group")
  vals <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],fixed)
  compare_tables(paste0("29sp14_",part),x,y,keys[[part]],vals,atol=1e-9,rtol=1e-10,
          thresholds=list(held_27=0,held_rna=0,remaining=0,change=0,fraction=1))
}
recorded <- record(replay,"ranked.tsv")
fits <- readRDS(file.path(out,"rank_assignments.rds"))
for (i in seq_len(nrow(recorded))) {
  r <- recorded[i]
  check <- fits[[paste(r$mark,r$mode,r$half)]]
  y <- matrix(readBin(file.path(replay,paste0(r$number,".bin")),"double",n=5*r$n,endian="little"),ncol=5L)
  z <- check$sites
  stopifnot(nrow(z)==r$n,identical(z$landmark,paste0("ub_",y[,1])),
        all(z$selected==y[,2]),paste(check$fields,collapse=",")==r$fields)
  recorded[i,c("weight_error","score_error"):=list(max(abs(z$higher-y[,3]),abs(z$lower-y[,4])),
                                      max(abs(z$score-y[,5])))]
}
print(recorded[,.(selected=sum(n),max_weight=max(weight_error),max_score=max(score_error))])
write_precise(recorded,"verification/chromatin/29sp14_assignments.tsv")
stopifnot(max(recorded$weight_error)<1e-10,max(recorded$score_error)<1e-10)
ranks <- readRDS(file.path(out,"normal_ranks.rds"))
known <- record(replay,"ranks.tsv.gz")
stopifnot(identical(ranks$landmark,known$landmark))
fields <- setdiff(names(ranks),c("landmark","chrom"))
for (k in fields) stopifnot(all(round(ranks[[k]]*2*nrow(ranks))==round(known[[k]]*2*nrow(ranks))))
compare_tables("29sp16_ranks",ranks,known,"landmark",fields,1e-14)
compare_tables("29sp16_correlations",new("laas_correlations.tsv"),old("laas_correlations.tsv"),
       c("scope","reference","mark"),c("rho","low","high","minimum","maximum"),1e-10,
       thresholds=list(rho=0,low=0,high=0))
# The same ridge tolerances and binary32 reductions as 29d.
np <- reticulate::import("numpy",convert=FALSE)
f32_sum <- function(x) as.numeric(reticulate::py_to_r(np$sum(np$array(x,dtype="float32"))))
stored_terms <- function(traces,target) {
  y <- traces[[target]]
  center <- float32(f32_sum(y)/length(y))
  data.table(chrom=traces$chrom,response=y)[,.(outcome=target,
      sst=f32_sum(float32(float32(response-center)^2)),sum=f32_sum(response),ss=f32_sum(float32(response^2))),by=chrom]
}
compare_tables("29sp17_models",new("laas_models.tsv"),old("laas_models.tsv"),
        c("cohort","model","outcome"),c("q2","rho","mae"),2e-11,thresholds=list(q2=0,rho=0))
features <- new("laas_predictors.tsv")[,.(fields=paste(field,collapse=",")),by=model]
for (scope in c("training","holdout","all")) {
   compare_tables(paste0("29sp17_",scope,"_fields"),features,record(replay,paste0("columns_",scope,".tsv")),"model")
   tag <- paste0("29sp17_",scope)
   x <- readRDS(file.path(out,paste0("laas_predictions_",scope,".rds")))
   y <- record(replay,paste0("predictions_",scope,".tsv.gz"))
   stopifnot(identical(x$landmark,y$landmark))
   # Pandas prints the observed float32 columns without padded digits.
   y[,me3_d:=float32(me3_d)]
   y[,focal_d:=float32(focal_d)]
   pred <- grep("__",names(x),value=TRUE)
   compare_tables(paste0(tag,"_predictions"),x,y,"landmark",pred,atol=2e-11,
                  thresholds=setNames(as.list(rep(0,length(pred))),pred))
   file <- paste0("laas_model_blocks_",scope,".tsv.gz")
   a <- new(file)
   b <- old(file)
   key <- c("model","outcome","chrom")
   compare_tables(paste0(tag,"_sse"),a[,.(model,outcome,chrom,n,sse)],
             b[,.(model,outcome,chrom,n,sse)],key,"sse",atol=2e-11,rtol=2e-12)
   target <- rbindlist(lapply(c("me3_d","focal_d"),function(k)stored_terms(x,k)))
   repeated <- target[b[,..key],on=c("chrom","outcome")]
   historic <- b[,.(model,chrom,outcome,sst=float32(sst),sum=float32(sum),ss=float32(ss))]
   compare_tables(paste0(tag,"_reductions"),repeated,historic,key)
}
cat("Verified 437184 individual forecasts, model fields and original chromosome reductions.\n")
