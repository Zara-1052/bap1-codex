# Shared comparisons for 29s. Integer codes, identities, support,
# filters and term order are exact. Original and R logistic fits
# differ in iteration stopping. Allow 2e-10 on each normalized
# mass and on log means, 2e-8 relative for effective counts or
# propagated limits. Test biologically used signs separately.
side_keys <- c("driver","region","model","frac")
side_directory <- Sys.getenv("BAP1_SIDE_REPLAY")
out <- "29_sides/tables"
side_check <- function(label,name,keys,exact=character(),signs=character(),
                       atol=2e-10,rtol=2e-8,measures=NULL) {
  fresh <- new(name)
  previous <- old(name)
  if (is.null(measures))
    measures <- setdiff(names(previous)[vapply(previous,is.numeric,TRUE)],c(keys,exact))
  compare_tables(label,fresh,previous,keys,measures,atol=atol,rtol=rtol,
                 thresholds=setNames(as.list(rep(0,length(signs))),signs))
}
# Compare every split before cancellation across opposite orientations.
check_splits <- function(prefix,series_name,label) {
  ids <- record(side_directory,"sites.tsv")
  designs <- record(side_directory,"terms.tsv")[series==series_name]
  rosters <- readRDS(file.path(out,paste0(prefix,"_assignments.rds")))
  support <- new(paste0(prefix,"_support.tsv.gz"))
  if (series_name=="response") support[,scope:="complete"]
  expected <- designs[,.(scope,driver,region,model,frac,split,n_sites,used,right,cut)]
  stopifnot(nrow(support)==nrow(expected),identical(support$split,expected$split))
  actual <- support[,names(expected),with=FALSE]
  actual[,position:=.I]
  expected[,position:=.I]
  compare_tables(paste0(label,"_order"),actual,expected,"position","cut",atol=1e-12)
  results <- vector("list",nrow(designs))
  j <- 0L
  for (roster in rosters) {
    i <- match(roster$landmark,ids$landmark)
    stopifnot(!anyNA(i),!anyDuplicated(i))
    for (pick in roster$picks) {
      j <- j+1L
      fit <- designs[j]
      n <- fit$used
      file <- file.path(side_directory,paste0(fit$fit,".bin"))
      original <- matrix(readBin(file,"double",n=5L*n,size=8L,endian="little"),ncol=5L)
      fields <- paste(pick$columns,collapse=",")
      if (!nzchar(fields)) fields <- NA_character_
      if (!identical(fields,fit$columns) || n!=length(pick$index) || length(i)!=fit$n_sites ||
          !all(i[pick$index]==original[,1L]) || !all(pick$right==original[,2L])) {
        print(fit)
        print(head(cbind(actual=i[pick$index],expected=original[,1L],pick$right,original[,2L])))
        stop("Assignment changed in fit ",fit$fit)
      }
      err <- abs(pick$weight-original[,3L])
      results[[j]] <- data.table(fit=fit$fit,n=n,columns=fields,max_weight=max(err),
          site=ids$landmark[original[which.max(err),1L]],max_score=max(abs(pick$score-original[,4L])),
          max_verify=max(abs(pick$verify-original[,5L])),changed=sum((pick$weight>0)!=(original[,3L]>0)))
    }
  }
  report <- rbindlist(results)
  write_precise(report,file.path("verification/chromatin/fields",paste0(label,"_assignments.tsv")))
  print(report[,.(fits=.N,assignments=sum(n),weight=max(max_weight),score=max(max_score),
                  validation=max(max_verify),changed=sum(changed))])
  failures <- report[max_weight>2e-10 | max_score>1e-12 | max_verify>1e-12 | changed>0]
  if (nrow(failures)) {
    print(head(failures))
    stop("Check assignment files")
  }
}
effect_limits <- c("interaction","low","high","unpaired_low","unpaired_high","early","adult",
                   "early_low","early_high","adult_low","adult_high")

