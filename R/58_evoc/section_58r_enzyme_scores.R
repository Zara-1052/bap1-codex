# 58_evoc/section_58r_enzyme_scores.R
# Does the strand slope depend on which enzyme assay supplied the scores?
# Unit: a dyad with two measured strands in all 16 pools and its fixed sequence predictors.
# Inputs: 58q contexts and scores, 58c counts, 56a selections and 53d design.
# Outputs: tables/specific_slopes{,_support}.tsv.gz and specific_slopes_fits.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58r_enzyme_scores.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/specificity_inputs.R")
data <- specificity_data()
jobs <- chemical_assignments()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)
models <- list(original=c("A","B","TM","D1","shift_A","shift_TM"),
     maintenance=c("A","B","TM","D1_HM","shift_A","shift_TM"),
     OH=c("A","B","TM","D1_OH","shift_A","shift_TM"),
     UM=c("A","B","TM","D1_UM","shift_A","shift_TM"),
     other_A=c("A2","B","TM","D1_HM","shift_A","shift_TM"),
     cellular=c("A","B","T3_loss","T3_ace","D1_HM","shift_A","shift_TM"),
     both_external=c("A2","B","T3_loss","T3_ace","D1_HM","shift_A","shift_TM"))

# 1. Fit the original model first. The new HM, OH and UM columns
# use different substrates. The T3 columns are cellular changes in
# another system. Their coefficients do not identify enzyme activity.
one <- jobs[["11F"]]
i <- which(screen_sites(data$panel,"11")$gain & data$common>0)
outcome <- side_outcomes(data,one)
design <- cbind(intercept=1,data$scores[i,models$original])
print(lm.fit(design,outcome[i,1:4])$coefficients)
# 2. Cross-products permit exactly the same exclusions in the
# seven regressions. Independently check the main fit with QR.
coefficient_draws <- function(x,y,chrom,check) {
  local <- lapply(split(seq_along(chrom),chrom),function(j)
    crossprod(x[j,,drop=FALSE],cbind(x[j,,drop=FALSE],y[j,,drop=FALSE])))
  stopifnot(length(local)==19L)
  all <- Reduce("+",local)
  k <- ncol(x)
  moments <- c(list(all),lapply(local,function(a) all-a))
  estimates <- array(0,c(20,k,16))
  for (j in 1:20) {
    a <- moments[[j]][,1:k]
    stopifnot(kappa(a,exact=TRUE)<1e4)
    estimates[j,,] <- solve(a,moments[[j]][,-(1:k)])
  }
  if (check) stopifnot(max(abs(lm.fit(x,y)$coefficients-estimates[1,,]))<1e-8)
  estimates
}
# 3. Restrict normal gains by gene context or weak T3 preference
# and repeat the two endpoint models. Preserve each membership list.
one_screen <- function(job) {
  sets <- screen_sites(data$panel,job$screen)
  y <- side_outcomes(data,job)
  fits <- support <- members <- list()
  for (group in specific_groups) {
    base <- sets[[group]] & data$common>=1
    scopes <- list(all=base)
    if (group=="gain") {
      for (label in c("expressed","intergenic","low_counts")) scopes[[label]] <- base & data$context$group==label
      scopes$both_T3_weak <- base & data$quiet
    }
    for (scope in names(scopes)) {
      i <- which(scopes[[scope]])
      members[[paste(group,scope)]] <- i
      used <- if (scope=="all") names(models) else c("original","both_external")
      for (model in used) {
        method <- paste(scope,model,sep="_")
        columns <- models[[model]]
        x <- cbind(intercept=1,data$scores[i,columns,drop=FALSE])
        b <- coefficient_draws(x,y[i,],data$chrom[i],group=="gain" && model=="original")
        support[[length(support)+1L]] <- data.frame(group,method,screen=as.integer(job$screen),sex=job$sex,
                       dyads=length(i),genes=n_distinct(data$context$ensembl[i],na.rm=TRUE))
        for (j in seq_along(columns)) {
          k <- columns[j]
          fits[[paste(group,method,k)]] <- specific_fit(group,method,k,b[,1+j,])
        }
      }
    }
  }
  cat(job$screen,job$sex,length(fits),"coefficient records\n")
  list(fits=fits,support=bind_rows(support),members=members)
}
runs <- parallel::mclapply(jobs,one_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(runs,is.list,TRUE))
if (length(bad)) stop(runs[[bad[1]]])
summary <- summarize_specific(lapply(runs,"[[","fits"),jobs)
print(filter(summary,group=="gain",field=="T",effect=="adult",coef %in% c("A","A2")))
saveRDS(runs,file.path(evoc_tables,"specific_slopes_fits.rds"))
write_precise(bind_rows(lapply(runs,"[[","support")),file.path(evoc_tables,"specific_slopes_support.tsv.gz"))
write_precise(summary,file.path(evoc_tables,"specific_slopes.tsv.gz"))
cat(nrow(summary),"sequence effects in",evoc_tables,"\n")
