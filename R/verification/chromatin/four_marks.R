# 29mr comparisons. Require identical identities, threshold
# decisions and classes. Use 1e-9 for numerical weights and
# log means, 1e-9 + 1e-10 relative for their derived ESS,
# and 1e-8 plus 1e-9 relative for t and quantile endpoints.
# The original 29l2 solver bounds also apply to all variants.
source("29_methyl/four_arms.R")
out <- methyl_root
replay <- Sys.getenv("BAP1_FOUR_REPLAY")
proof <- "verification/chromatin"
mr_fields <- function(x,skip=character()) setdiff(names(x)[vapply(x,is.numeric,TRUE)],skip)
mr_zero <- function(x) setNames(rep(list(0),length(x)),x)
mr_path <- function(name) if (startsWith(name,"methyl_disjoint_direct_")) file.path(replay,"direct") else reference
mr_check <- function(tag,name,key,continuous=NULL,exact=character(),thresholds=list(),tol=1e-8,rel=1e-9,chars=character()) {
  x <- new(name,chars=chars)
  y <- record(mr_path(name),name,chars=chars)
  if (is.null(continuous)) continuous <- mr_fields(y,c(key,exact))
  compare_tables(tag,x,y,key,continuous,tol,rel,thresholds=thresholds)
}
solver_checks <- function(tag,name,key,where,indices,minimum=40) {
  x <- new(name,chars=indices)
  y <- record(mr_path(name),name,chars=indices)
  common <- c("n_terms","rank","converged","minimum_ess","maximum_weight","dual_value")
  thresholds <- intersect(names(x),c("cut_m","cut_k","threshold_m","threshold_k"))
  fields <- c(key,indices,thresholds,intersect(c("baseline_m_id","verify_m"),names(x)),common)
  compare_tables(paste0(tag,"_fit"),x[,..fields],y[,..fields],key,
     c(thresholds,"minimum_ess","maximum_weight","dual_value"),1e-9,1e-10,
     thresholds=list(minimum_ess=minimum,maximum_weight=.35))
  compare_tables(paste0(tag,"_cuts"),x[,c(key,thresholds),with=FALSE],
                 y[,c(key,thresholds),with=FALSE],key,thresholds,1e-12)
  flags <- c(key,"iterations","bfgs_success","bfgs_status","bfgs_message","n_refine","status",
             "message","final_gradient","max_weight_change","max_smd")
  solver <- merge(x[,..flags],y[,..flags],by=key,suffixes=c("_R","_scipy"))
  write_precise(solver,file.path(proof,paste0(tag,"_solver.tsv.gz")))
  stopifnot(max(x$max_smd)<=1e-6,max(x$final_gradient,na.rm=TRUE)<=1e-8)
  if (!is.null(where)) {
    z <- record(where,name,chars=indices)
    metrics <- c("minimum_ess","maximum_weight","dual_value","max_smd","final_gradient","max_weight_change")
    compare_tables(paste0(tag,"_scipy"),z,y,key,metrics,1e-10,1e-10)
  }
  cat(nrow(x),"fits,",sum(!x$bfgs_success,na.rm=TRUE),"R and",sum(!y$bfgs_success,na.rm=TRUE),
      "SciPy BFGS warnings, final max R residual",max(x$max_smd),"\n")
  x
}
fit_checks <- function(path,index,labels,weights) {
  group <- readBin(file.path(path,paste0(index,".group")),integer(),size=1L,n=length(labels)+1L)
  mass <- readBin(file.path(path,paste0(index,".weight")),numeric(),size=8L,endian="little",n=length(labels)+1L)
  stopifnot(length(labels)==length(group),length(mass)==length(weights))
  err <- abs(weights-mass)
  wrong <- which(group!=labels | err>1e-9 | (weights>0)!=(mass>0))
  if (length(wrong)) {
    i <- wrong[1L]
    print(data.frame(row=i,group=group[i],class=labels[i],weight=weights[i],source=mass[i]))
    stop("Different arm or weight at ",index)
  }
  data.table(index,n=length(labels),max_abs=max(err),which_row=which.max(err),mismatch=length(wrong))
}
