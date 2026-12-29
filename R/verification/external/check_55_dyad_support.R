# Rscript verification/external/check_55_dyad_support.R
# The reference review did not retain the fractional weights. Compare
# every assignment against its read-only functions, using independently
# reconstructed dyads and the ordered fit. Require identical rank splits
# and support. A 1e-14 tolerance covers normalizing the plain arm mass.
source("55_regulatory/dyad_audit.R")
source("55_regulatory/exact_context.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../reviews/match_audit"))
original <- reticulate::py_run_string("
from pathlib import Path
import numpy as np
import audit as review
import os
review.S=Path(os.environ['WORK'])/'scratch'/'match_audit'/'dyads.npz'
z,site,chrom,pos,code,count,depth,actual,w,calibration,support=review.source()
arm=z.flag_both.to_numpy()[site]
n=z.n.to_numpy()[site]
def setup(i):
    global plain,base,profile
    r=list(calibration.itertuples())[i]
    screen,sex,pre,post=review.check_pools(r)
    profile=[count[k][:,pools].mean(1) for k in ('total','hmc') for pools in (pre,post)]
    v=review.selected(w,screen,sex,'core','calibrated').set_index('site')
    base=v.weight.reindex(z.index,fill_value=0).values[site]/n
    plain=z['gain'+screen].to_numpy()[site].astype(float)/n
    for label in [True,False]:plain[arm==label]/=plain[arm==label].sum()
    return review.rank_weights(profile[1]-profile[0],site)
def equalize(criterion,width,weighted):
    word=(code//16)%16 if criterion==4 else code
    return review.exact_weight(base if weighted else plain,arm,word,profile,width)
",local=FALSE,convert=FALSE)
labs <- read.delim("45_acquisition/tables/libraries.tsv")
cal <- read.delim("55_regulatory/tables/calibration_gain_quadratic.tsv")
weights <- readRDS("55_regulatory/ordered/gain_quadratic_main_weights.rds")
x <- audit_data()
record <- list()
compare <- function(i,label,a,b,tol) {
  stopifnot(length(a)==length(b),all(is.finite(a)),all(is.finite(b)))
  delta <- abs(a-b)
  data.frame(i,label,dyads=length(a),selected=sum(a>0),support_changes=sum((a>0)!=(b>0)),
      max_error=max(delta),failed=sum(delta>tol),tolerance=tol,site=x$site[which.max(delta)])
}
for (i in 1:8) {
  role <- pool_roles(cal[i, ],labs)
  ref <- original$setup(i-1L)
  profile <- reference_profile(x,role)
  rank <- thirds(profile[,2]-profile[,1],x$window)
  record[[paste(i,"low")]] <- compare(i,"low",rank$low,array_from_file(ref[[0L]]),0)
  record[[paste(i,"high")]] <- compare(i,"high",rank$high,array_from_file(ref[[1L]]),0)
  w <- subset_fit(weights,role,"core","calibrated")
  base <- w$weight[match(x$site,w$site)]/x$n
  base[is.na(base)] <- 0
  plain <- as.numeric(x$windows[[paste0("gain",role$screen)]][x$window])/x$n
  for (arm in c(TRUE,FALSE)) plain[x$arm==arm] <- plain[x$arm==arm]/sum(plain[x$arm==arm])
  for (weighted in c(FALSE,TRUE)) for (rule in c("4_10","8_10","8_20")) {
    size <- as.integer(substr(rule,1,1))
    width <- as.integer(substr(rule,3,4))
    word <- if (size==4L) (x$code%/%16)%%16 else x$code
    fit <- same_context(if (weighted) base else plain,x$arm,word,profile,width)
    old <- original$equalize(size,width,weighted)
    stopifnot(fit$cells==as.numeric(reticulate::py_to_r(old[[1L]])))
    key <- paste(rule,if (weighted) "weighted" else "plain")
    record[[paste(i,key)]] <- compare(i,key,fit$weight,array_from_file(old[[0L]]),1e-14)
  }
}
evidence <- dplyr::bind_rows(record)
write_precise(evidence,"verification/external/55_dyad_support.tsv")
print(aggregate(cbind(dyads,support_changes,failed)~label,evidence,sum))
stopifnot(!any(evidence$support_changes>0),!any(evidence$failed>0))
