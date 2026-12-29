# Rscript verification/external/check_51_weights.R
# Verify disjoint measurements and every site membership. The earlier
# implementation returns summaries without site weights. Ask its
# in-memory copy to return the existing weights immediately after
# normalization. No original output is written. Use 1e-12 absolute
# tolerance on multipliers and require exact zero/nonzero status.
source("51_dyads/positions.R")
source("51_dyads/baseline.R")
source("51_dyads/within.R")
source("shared/precision.R")
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
sys$path$insert(0L,normalizePath("../investigations/dyads"))
original <- reticulate::py_run_string("
import inspect
import conditional as c
import within as original
import numpy as np
text=inspect.getsource(c.matched).split('    p=sum_by(weights)')[0]
exec(text+'    return weights\\n',c.__dict__)
def study(name):
    global y,w,chrom,zone,reg,dyad,locus
    y,w,chrom,zone,reg,dyad=c.sample(name)
    locus=original.unique_key([chrom,reg])
    return locus
def measure(i,j):
    global values
    values=c.site_metrics(y,i,j)
    return values
def groups(rule):
    if rule=='S10':return np.rint(values[:,0]*20).astype(int)//200
    if rule=='MH10':
        h=np.rint(values[:,1]*20).astype(int)
        m=np.rint((values[:,0]-values[:,1])*20).astype(int)
        return (m//200)*11+h//200
    return c.categories(values,rule)
def global_w(rule,method,minimum):
    return c.matched(groups(rule),zone,w,chrom,values,method,minimum)
def local_w(rule,side,width,limit):
    if side==-1:
        l=locus
        cell=original.unique_key([l,groups(rule)])
        arm=zone
    else:
        use=zone==side
        l=original.unique_key([locus[use]])
        cell,arm=original.tilt(l,values[use],width,limit)
    wt,used=original.weights(l,cell,arm)
    return cell,arm,wt,used
",local=FALSE,convert=FALSE)
cells <- readRDS("51_dyads/tables/matched_cells.rds")
records <- list()
verify <- function(tag,a,b) {
  stopifnot(length(a)==length(b),!anyNA(a),!anyNA(b))
  data.frame(label=tag,n=length(a),supported=sum(a>0),switches=sum((a>0)!=(b>0)),max_abs=max(abs(a-b)))
}
for (panel in screen_panels) {
  m <- load_windows(panel)
  site <- m$sites
  locus <- compact_key(site$chr,site$center)
  stopifnot(all(locus-1L==array_from_file(original$study(panel))))
  for (pair in test_pools) {
    tag <- paste(pair,collapse="_")
    x <- site_metrics(m$rates,pair)
    expect <- array_from_file(original$measure(pair[1],pair[2]))
    stopifnot(max(abs(x-expect))<1e-12)
    for (rule in c("raw","S5","S2.5","S1","MH5","MH2.5","S2.5_H5","S1_H1")) {
      code <- baseline_group(x,rule)
      stopifnot(all(code==array_from_file(original$groups(rule))))
      targets <- if (rule %in% c("S1","MH2.5","S2.5_H5")) c("overlap","core","flank") else "overlap"
      for (distribution in targets) {
        limits <- if (rule %in% c("MH2.5","S1_H1") && distribution=="overlap") c(10L,1L) else 10L
        for (minimum in limits) {
          key <- paste(panel,rule,distribution,minimum,tag)
          a <- cells[[key]]
          multipliers <- c(a$core_multiplier,a$flank_multiplier)
          w <- site$weight*multipliers[1L+code+nrow(a)*site$zone]
          ref <- array_from_file(original$global_w(rule,distribution,minimum))
          records[[key]] <- verify(key,w,ref)
        }
      }
    }
    for (zone in -1:1) {
      use <- zone== -1L | site$zone==zone
      id <- compact_key(locus[use])
      rules <- if (zone== -1L) c("S10","S5","S1","MH10","MH5","MH2.5") else
                                  c("bin5_delta20","bin10_delta20","bin5_delta10")
      for (j in seq_along(rules)) {
        rule <- rules[j]
        width <- c(5L,10L,5L,0L,0L,0L)[j]
        limit <- c(.2,.2,.1,0,0,0)[j]
        key <- paste(panel,rule,zone,tag)
        if (zone== -1L) {
          arm <- site$zone
          cell <- compact_key(id,baseline_group(x,rule))
        } else {
          q <- share_extremes(id,x[use,,drop=FALSE],width,limit)
          cell <- q$cell
          arm <- q$arm
        }
        local <- within_weights(id,cell,arm)
        prior <- original$local_w(rule,zone,width,limit)
        stopifnot(all(cell-1L==array_from_file(prior[[0L]])),all(arm==array_from_file(prior[[1L]])),
                  all(local$used==array_from_file(prior[[3L]])))
        records[[key]] <- verify(key,local$weight,array_from_file(prior[[2L]]))
      }
    }
    cat(panel,tag,length(records),"weight vectors checked\n")
  }
}
out <- do.call(rbind,records)
write_precise(out,"verification/external/51_weights.tsv")
stopifnot(all(out$switches==0),max(out$max_abs)<=1e-12)
print(colSums(out[2:4]))
print(max(out$max_abs))
