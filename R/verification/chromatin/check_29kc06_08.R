source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_k36_context/forecast_terms.R")
source("shared/measurements.R")
out <- forecast_root
scratch <- Sys.getenv("BAP1_CONTEXT_REPLAY")
proof <- "verification/chromatin"
models <- names(families())
key <- c("training","testing","target","model")
draws <- readRDS(file.path(out,"draws.rds"))
# The two planned runs have freshly replayed source comparators.
# Restore compressed decimal binary32 fields to their source
# value before comparing to native full-resolution predictors.
# The archived refit bound was 1e-8. Use 1e-9 for predictions
# and regression terms and 1e-8 for sums of squares, with exact
# event, cutoff and assignment decisions.
observed <- list()
for (stage in stages) {
  prefix <- paste0("propensity_",stage,"_")
  tag <- paste0("29kc_",stage,"_")
  current <- function(name)new(paste0(prefix,name))
  prior <- function(name)record(scratch,paste0(prefix,name))
  original <- prior("inputs.tsv.gz")
  values <- current("inputs.tsv.gz")
  single <- c("gc","atac_c","ring_c","z_c","e_ub_c","e_ac_c")
  if (stage=="normal") single <- c(single,"ub_base","ub_response")
  original[,(single):=lapply(.SD,float32),.SDcols=single]
  fields <- setdiff(names(original)[vapply(original,is.numeric,TRUE)],"center")
  compare_tables(paste0(tag,"inputs"),values,original,"landmark",fields,1e-10)
  compare_tables(paste0(tag,"terms"),current("features.tsv"),prior("features.tsv"),c("model","feature"))
  compare_tables(paste0(tag,"coefficients"),current("coefficients.tsv.gz"),prior("coefficients.tsv.gz"),
      c(key,"omitted","feature"),"coefficient",1e-9)
  compare_tables(paste0(tag,"forecasts"),current("prediction.tsv.gz"),prior("prediction.tsv.gz"),
      c(key[1:3],"landmark"),c("baseline","observed",models),1e-9)
  compare_tables(paste0(tag,"errors"),current("errors.tsv.gz"),prior("errors.tsv.gz"),
      c(key,"chrom"),c("sse","null"),1e-8)
  compare_tables(paste0(tag,"quality"),current("quality.tsv"),prior("quality.tsv"),key,
     c("Q2","low","high","mae","spearman","peak_auc","auc_low","auc_high","share_change","change_low","change_high"),
     1e-9,thresholds=list(low=0,high=0,change_low=0,change_high=0,auc_low=.5,auc_high=.5))
  compare_tables(paste0(tag,"events"),current("events.tsv"),prior("events.tsv"),c(key,"event"),
      c("high_fraction","low_fraction","difference","difference_low","difference_high",
         "ratio","ratio_low","ratio_high","captured"),1e-9,
      thresholds=list(difference_low=0,difference_high=0,ratio_low=1,ratio_high=1))
  compare_tables(paste0(tag,"contrasts"),current("contrasts.tsv"),prior("contrasts.tsv"),
      c(key[1:3],"base","extended"),grep("^gain_",names(prior("contrasts.tsv")),value=TRUE),1e-9,
      thresholds=list(gain_Q2_low=0,gain_Q2_high=0,gain_auc_low=0,gain_auc_high=0,gain_fraction_low=0,gain_fraction_high=0))
  target <- readBin(file.path(scratch,paste0(stage,"_all_mutant_sequence.draws")),integer(),
           n=length(draws)+1L,size=4L,endian="little")
  stopifnot(length(target)==length(draws),all(as.vector(t(draws))==target))
  scores <- readRDS(file.path(out,paste0(prefix,"prediction.rds")))
  decisions <- readRDS(file.path(out,paste0(prefix,"decisions.rds")))
  masks <- decisions[,{
    stem <- file.path(scratch,paste(stage,training[1L],target[1L],model[1L],sep="_"))
    source <- readBin(paste0(stem,".score"),numeric(),n=.N+1L,endian="little")
    top <- readBin(paste0(stem,".top"),integer(),size=1L,n=.N+1L)
    boundary <- readBin(paste0(stem,".tied"),integer(),size=1L,n=.N+1L)
    ids <- scores$training==training[1L] & scores$target==target[1L]
    native <- scores[[model[1L]]][ids]
    stopifnot(length(native)==.N,length(top)==.N,length(boundary)==.N,length(source)==.N,
       identical(position,seq_len(.N)),identical(scores$landmark[ids],values$landmark))
    list(n=.N,selected_changes=sum(top!=selected),tie_changes=sum(tied!=boundary),
         largest=max(abs(native-source)),rank_changes=sum(rank(source)!=rank(native)))
  },by=key]
  print(masks[,.(n=sum(n),changed=sum(selected_changes),ties=sum(tie_changes),max=max(largest),ranks=sum(rank_changes))])
  observed[[stage]] <- masks
}
all <- rbindlist(observed,idcol="stage")
write_precise(all,file.path(proof,"29kc08_selections.tsv"))
stopifnot(all$selected_changes==0,all$tie_changes==0,all$largest<1e-9)

