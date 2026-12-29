# Rscript verification/external/check_55_weights.R
# Most historical models only published group summaries. Recompute the
# original site, arm, covariate, stratum and weight arrays in memory.
# A fitted prediction can differ by 1e-7 points in check_55a. Its square
# has units of points squared. Allow 3e-5 there, 1e-7 elsewhere, 1e-11
# absolute on weights. Require exact site IDs, bins and zero status.
source("55_regulatory/local_matches.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"),JOBLIB_MULTIPROCESSING="0")
pools <- dna_pools()
windows <- regulatory_grid()
meta <- data.frame(sex_folds,direction="gain")
region <- readRDS("55_regulatory/tables/neighborhoods.rds")
spatial <- grep("^R[012]_",names(region),value=TRUE)
# Use only the source functions producing model inputs and weights.
# Disable the single output of geography() before evaluating it.
reference <- function() {
  sys <- reticulate::import("sys",convert=FALSE)
  sys$path$insert(0L,normalizePath("../code/core"))
  sys$path$insert(0L,normalizePath("../investigations/regulatory_dna"))
  reticulate::py_run_string("
import numpy as np
import match as old
import geography as geo
geo.write=lambda *args,**kwargs:None
q=old.load()
q['ub_loss']=old.pd.read_parquet(old.XFILE,columns=['ub_loss'],use_threads=False).ub_loss
locations,spatial=geo.geography(q)
def prepare(e,a,sex):
    global t,arms,z,stages
    meta,t=next(old.assignments(q,'gain','quadratic',only=[(e,a,sex)]))
    arms=old.contrasts(t)
    index,comparison,_=arms['KR_vs_Ac']
    z=t[index|comparison].join(locations,how='left')
    z['case']=index[index|comparison]
    z['pct_positive']=z.ub_d>0
    z['pct_high']=z.ub_d>=.25
    for h in geo.UBS:z[h+'_sq']=z[h]**2
    z['late_pair']=z.ub_d*z.ub_c
    z['early_pair']=z.ub12_d*z.ub12_c
    for marker,k in [('T','total'),('M','mc'),('H','hmc')]:
        z[marker+'_lower5']=z[k+'_adult']<-5-1e-6
        z[marker+'_higher5']=z[k+'_adult']>5+1e-6
    stages={(scope,model):(sel,group,features) for scope,model,sel,group,features in geo.stages(z)}
def score(x,features,arm,groups):
    design=x[features].to_numpy(float)
    w,d=old.bal.fit(design,arm,groups)
    return (x.index.to_numpy(),arm,groups,design,w,np.array(features,dtype='U'))
def arm_fit(contrast,mode,model):
    case,other,omit=arms[contrast]
    valid,_=old.subset(t,mode)
    include=valid&(case|other)
    x=t[include]
    terms,rule=old.combinations(omit,mode)[model]
    return score(x,terms,case[include],old.strata(x,rule))
def place_fit(scope,model):
    mask,groups,terms=stages[scope,model]
    metrics=geo.VARS+(spatial+old.ac.REGION if scope=='imaging' else [])
    keep=mask&np.isfinite(z[list(set(metrics+terms))].to_numpy(float)).all(1)
    x=z[keep]
    ids=groups[keep]
    if ids.dtype==object:ids=ids.astype('U')
    return score(x,terms,x.case.to_numpy(),ids)
",local=FALSE,convert=FALSE)
}
audit_fit <- function(tag,x,arm,bin,terms,original) {
  sites <- array_from_file(original[[0L]])
  k <- array_from_file(original[[1L]])
  groups <- array_from_file(original[[2L]])
  design <- array_from_file(original[[3L]])
  old <- array_from_file(original[[4L]])
  labels <- array_from_file(original[[5L]])
  stopifnot(length(sites)==nrow(x),all(sites==x$site),all(k==arm),all(groups==bin),
            length(labels)==length(terms),all(labels==terms))
  fit <- stratified_overlap(x[terms],arm,bin)
  difference <- abs(as.matrix(x[terms])-design)
  squared <- terms %in% cross_terms
  delta <- abs(fit$weights-old)
  data.frame(tag,sites=nrow(x),case=sum(arm),terms=length(terms),
      input_error=max(0,difference[,!squared,drop=FALSE]),product_error=max(0,difference[,squared,drop=FALSE]),
      changed_support=sum((fit$weights>0)!=(old>0)),max_weight_error=max(delta),
      site=x$site[((which.max(delta)-1L)%/%2L)+1L])
}
assignment <- function(i) {
  ref <- reference()
  info <- meta[i, ]
  ref$prepare(info$early,info$adult,info$test_sex)
  t <- normal_panel(windows,info,pools)
  results <- list()
  for (contrast in c("KR_vs_Ac",partners,separate_marks)) {
    arms <- chromatin_arms(t,contrast)
    modes <- if (contrast=="KR_vs_Ac") c("core","common","atlas","regional") else c("core","common")
    for (mode in modes) {
      valid <- available_windows(t,mode)$eligible
      use <- valid & (arms$case | arms$other)
      x <- t[use, ]
      models <- balancing_models(mode,arms$omit)
      for (model in names(models)) {
        rule <- switch(model,raw="none",covered="none",fine="fine",screen="screen","normal")
        key <- paste(i,contrast,mode,model)
        results[[key]] <- audit_fit(key,x,arms$case[use],profile_bins(x,rule),models[[model]],
                                   ref$arm_fit(contrast,mode,model))
      }
    }
    cat(i,contrast,length(results),"fits\n")
  }
  z <- join_neighborhoods(t,region)
  peak <- z$ub_gain & !z$ub_loss
  for (scope in c("peaks","rise","high","same_gene","same_200kb","imaging")) {
    mask <- switch(scope,peaks=peak,rise=peak & z$ub_d>=.1,high=peak & z$ub_d>=.25,
                   same_gene=!is.na(z$gene),same_200kb=!is.na(z$block),imaging=rep(TRUE,nrow(z)))
    groups <- switch(scope,same_gene=z$gene,same_200kb=z$block,profile_bins(z))
    fields <- c(local_metrics,if (scope=="imaging") c(spatial,regional_terms))
    models <- local_models(scope,spatial)
    for (model in names(models)) {
      terms <- models[[model]]
      keep <- mask & rowSums(!is.finite(as.matrix(z[union(fields,terms)])))==0
      key <- paste(i,scope,model)
      results[[key]] <- audit_fit(key,z[keep, ],z$case[keep],groups[keep],terms,ref$place_fit(scope,model))
    }
  }
  dplyr::bind_rows(results)
}
parts <- parallel::mclapply(1:8,assignment,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
summary <- dplyr::bind_rows(parts)
write_precise(summary,"verification/external/55_weights.tsv")
print(head(summary[order(-summary$max_weight_error), ]))
cat(nrow(summary),"comparisons,",sum(summary$sites),"individual weights\n")
stopifnot(nrow(summary)==1176L,all(summary$input_error<=1e-7),all(summary$product_error<=3e-5),
          all(summary$changed_support==0),all(summary$max_weight_error<=1e-11))
