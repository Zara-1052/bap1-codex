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
source("29_me1_prediction/model_terms.R")
out <- prediction_root
replay <- Sys.getenv("BAP1_MP_REPLAY")
key <- c("scope","outcome","version")
models <- c(key,"model")
terms <- new("model_terms.tsv")
draws <- readRDS(file.path(out,"chromosome_draws.rds"))
detail <- list()
# Predictions and limits permit 1e-8, a tenth of the original
# independent lm check. Coefficients are on original scales
# including rare masks and near-linear combinations. Require
# 1e-7 absolute or 1e-10 relative. All signs, ranks of errors,
# columns and block membership must agree.
for (phase_name in phases) {
  path <- file.path(replay,phase_name)
  prior <- if (phase_name=="initial") reference else path
  prefix <- paste0("me1_prediction_",phase_name,"_")
  compare <- function(name,keys,real,limit=1e-8,threshold=list()) {
    file <- paste0(prefix,name)
    x <- new(file)
    y <- record(prior,file)
    if (is.function(real)) real <- real(y)
    tag <- paste0("29mp04_",phase_name,"_",sub("[.].*","",name))
    compare_tables(tag,x,y,keys,real,limit,1e-10,threshold)
    if (phase_name=="initial")
      compare_tables(paste0(tag,"_replay"),record(path,file),y,keys,real,limit,1e-10,threshold)
  }
  compare("summary.tsv",models,c("Q2","chr_lo","chr_hi","rmse","sd0"),
          threshold=list(Q2=0,chr_lo=0,chr_hi=0))
  compare("comparisons.tsv",c(key,"reduced","full"),c("delta","lower","upper"),
          threshold=list(delta=0,lower=0,upper=0))
  compare("coefficients.tsv",c(models,"feature"),c("coefficient","low","high","min_fold","max_fold"),
          1e-7,list(coefficient=0,low=0,high=0))
  compare("folds.tsv.gz",c(models,"chrom"),c("error","null"),1e-9)
  compare("predictions.tsv.gz",c(key,"id","block"),
        function(x)setdiff(names(x),c(key,"chrom","id","block")))
  index <- record(path,"predictions.tsv")
  requested <- terms[phase==phase_name,c(models,"predictors"),with=FALSE]
  compare_tables(paste0("29mp03_models_",phase_name),requested,index[,names(requested),with=FALSE],models)
  sampling <- readBin(file.path(path,"draws.bin"),integer(),size=4L,n=length(draws)+1L,endian="little")
  stopifnot(identical(as.integer(t(draws)),sampling))
  fits <- readRDS(file.path(out,paste0(prefix,"details.rds")))
  for (fit in fits) {
    patterns <- index[fit$test,on=key]
    i <- patterns[model=="me1",index]
    z <- record(path,paste0(i,".tsv.gz"))
    units <- fit$units
    stopifnot(identical(units$id,z$id),identical(units$chrom,z$chrom),all(patterns$n==nrow(units)),
        identical(colnames(fit$predictions),patterns$model),max(abs(units$weight-z$weight))<1e-14)
    if ("block" %in% names(units)) stopifnot(identical(units$block,z$block))
    read_values <- function(name) readBin(file.path(path,name),numeric(),n=nrow(z)+1L,size=8L,endian="little")
    baseline <- read_values(paste0(i,".null"))
    stopifnot(length(baseline)==nrow(units),max(abs(units$held_mean-baseline))<1e-10)
    for (j in seq_len(nrow(patterns))) {
      expected <- read_values(paste0(patterns$index[j],".pred"))
      error <- abs(fit$predictions[,j]-expected)
      worst <- which.max(error)
      observation <- max(abs(units$observed-z$observed))
      detail[[length(detail)+1L]] <- cbind(phase=phase_name,patterns[j],max_y=observation,
        max_gap=max(error),worst_id=z$id[worst],worst_chr=z$chrom[worst],
        block=if ("block" %in% names(z)) z$block[worst] else NA)
      if (length(expected)!=nrow(units) || max(error)>1e-8 || observation>1e-9) {
        print(detail[[length(detail)]])
        stop("Held predictions disagree")
      }
    }
  }
}
summary <- rbindlist(detail)
print(summary[,.(models=.N,points=sum(n),largest=max(max_gap),response=max(max_y)),by=phase])
write_precise(summary,"verification/chromatin/29mp04_all_models.tsv")
old_rows <- record("verification/chromatin","29mp03_initial_row_index.tsv.gz")
membership <- readRDS(file.path(out,"memberships.rds"))
stopifnot(all(old_rows$id==membership$id),identical(old_rows$block,membership$block))
print(membership[,.(reindexed=sum(row!=old_rows$row[.I])),by=scope])
first <- record("verification/chromatin/29mp04_first","me1_prediction_initial_summary.tsv")
second <- new("me1_prediction_initial_summary.tsv")
impact <- merge(first,second,by=models)
impact[,gap:=Q2.y-Q2.x]
print(impact[abs(gap)>1e-8,.(affected=.N,largest=max(abs(gap))),by=.(scope,version)])
write_precise(impact[abs(gap)>1e-8,c(models,"Q2.x","Q2.y","gap"),with=FALSE],
          "verification/chromatin/29mp04_split_correction.tsv")
