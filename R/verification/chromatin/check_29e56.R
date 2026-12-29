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
source("29_polycomb/site_matching.R")
out <- match_root
original <- rbindlist(lapply(c("training","holdout","all"),function(use) {
  y <- old(paste0("forecast_",use,"_main_unsupported.tsv"))
  y[,c("scope","test"):=list(use,"forecast")]
}))
branch <- old("branch_holdout_support.tsv")[!is.na(reason),.(score=grouping,mode,reason,scope="holdout",test="branch")]
original <- rbind(original,branch,use.names=TRUE)
observed <- new("overlap_failures.tsv")
key <- c("scope","test","score","mode")
observed[,confirmed:=ifelse(!is.na(first_warning),"Perfect separation or prediction detected, parameter may not be identified",
                  sprintf("weighted standardized difference %.15g",largest_smd))]
matched <- merge(original,observed,by=key,all=TRUE,suffixes=c("_reference","_replayed"))
stopifnot(nrow(matched)==nrow(original),!anyNA(matched$reason_reference),!anyNA(matched$reason_replayed),
          !any(observed$final_support))
with_number <- grepl("weighted standardized difference",matched$reason_reference)
stopifnot(sum(with_number)==1L,all(matched$reason_reference[!with_number]==matched$confirmed[!with_number]),
   abs(matched$largest_smd[with_number]-as.numeric(sub(".* ","",matched$reason_reference[with_number])))<1e-12)
write_precise(matched,"verification/chromatin/fields/29e56_failures.tsv")
print(matched[,.(comparisons=.N),by=.(scope,test,reason_replayed)])
first <- readLines("../investigations/polycomb/logs/forecast_train.log")
second <- readLines("../investigations/polycomb/logs/holdout_reserved_branches.log")
stopifnot(any(grepl("assert bal.weighted_smd",first,fixed=TRUE)),any(grepl("AssertionError",first)),
   any(grepl("BalanceFailure: near-zero common support",second,fixed=TRUE)),
   !observed[scope=="training" & score=="e_z_c" & mode=="joint",initial_assertion],
   !observed[test=="branch",validated_support])
# Replay the pandas scalar comparison independently on the archived
# float32 field and compare the unique discrepant assignment exactly.
pd <- reticulate::import("pandas",convert=FALSE)
path <- file.path(reference,"rebalance/d.parquet")
frame <- pd$read_parquet(path,columns=as.list(c("landmark","k27me1_d")))
y <- frame[["k27me1_d"]]
bound <- as.numeric(reticulate::py_to_r(y$quantile(.25)))
historical <- array_from_file(y$le(as.numeric(bound))$to_numpy())
full_precision <- array_from_file(y$to_numpy())<=bound
row <- which(historical!=full_precision)
labels <- as.character(reticulate::py_to_r(frame[["landmark"]]$to_list()))
print(new("quartile_changes.tsv"))
stopifnot(length(row)==1L,labels[row]==new("quartile_changes.tsv")$landmark)
changes <- new("quartile_estimates.tsv")
stopifnot(sum(changes$change_ratio!=0)==30L,!any(changes$sign_change),!any(changes$interval_change))
print(changes[,.(affected=sum(change_ratio!=0),maximum=max(abs(change_ratio)),n_sign=sum(sign_change),
                 interval_change=sum(interval_change))])
# Additional coded subsets have no archived estimates. Check their
# actual site sets, denominators, balance, pooled values and ratios.
results <- list()
for (subgroup in c("distal","promoter","aclost","external")) for (scope in c("training","holdout","all")) {
  root <- file.path(out,"additional",subgroup)
  prefix <- paste0("forecast_",scope,"_",subgroup,"_")
  d <- matching_population(scope,subgroup)
  fits <- readRDS(file.path(root,paste0(prefix,"weights.rds")))
  for (fit in fits) {
    arms <- outer_quarters(d,fit$score[1L],TRUE)
    stopifnot(identical(arms$d$landmark,fit$landmark),identical(arms$high,fit$upper),
              abs(sum(fit$w_high)-1)<1e-12,abs(sum(fit$w_low)-1)<1e-12)
  }
  sig <- record(root,paste0(prefix,"samples.tsv"))
  fresh <- sig[,.(ratioD=mean(log2(upper[5:8]/lower[5:8]))-mean(log2(upper[1:4]/lower[1:4]))),
                 by=.(score,mode,window)]
  expected <- record(root,paste0(prefix,"ratios.tsv"))[window!="local_over_flank",.(score,mode,window,ratioD)]
  compare_tables(paste0("29e_extra_",scope,"_",subgroup),fresh,expected,c("score","mode","window"),"ratioD",
                 atol=2e-14,thresholds=list(ratioD=0))
  b <- record(root,paste0(prefix,"balance.tsv.gz"))
  stopifnot(max(abs(b$weighted_smd))<1e-5)
  results[[prefix]] <- data.table(scope,subgroup,n=nrow(d),estimated=length(fits),
      unsupported=nrow(record(root,paste0(prefix,"unsupported.tsv"))),largest_smd=max(abs(b$weighted_smd)))
}
print(rbindlist(results))
write_precise(rbindlist(results),"verification/chromatin/fields/29e_extra.tsv")
