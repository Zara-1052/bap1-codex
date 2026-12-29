# Rscript verification/external/check_47m.R
# Before rounding, permit 1e-11 absolute on transformed measurements,
# or one step at nine digits where exchange tables are used. Compare
# every membership, sign count, available subgroup and interval class.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
checks <- list()
keys <- list(switch_characteristics=c("panel","feature"),switch_rna=c("panel","stage","specification"),
             switch_quintiles=c("population","marker","group"),switch_extremes=c("population","marker","outcome"),
             switch_quintile_ids=c("population","id"))
for (tag in names(keys)) {
  key <- keys[[tag]]
  file <- paste0(tag,if (startsWith(tag,"switch_quint")) ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  continuous <- switch(tag,
    switch_characteristics=c("median","mean","q25","q75"),
    switch_quintiles=c("minimum","maximum",grep("_mean$",names(y),value=TRUE)),
    switch_extremes=c("high","low","delta","lo","hi","drop_min","drop_max"),character())
  checks[[tag]] <- compare_tables(x,y,tag,key,continuous,1e-11,
                                 if (tag=="switch_characteristics") 1e-11 else 1e-8)
  if (tag=="switch_extremes") {
    signs <- function(d) data.frame(d[key],sign(d[c("delta","lo","hi","drop_min","drop_max")]))
    checks$signs <- compare_tables(signs(x),signs(y),"intervals",key)
  }
}
# Regenerate the other reference assignments from the source code on
# original inputs in memory. Redirect its only file write to a no-op.
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"),JOBLIB_MULTIPROCESSING="0")
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
sys$path$insert(0L,normalizePath("../investigations/progression"))
original <- reticulate::py_run_string("
import switching as s
import pandas as pd
s.write=lambda *a,**kw: None
d=s.build()
sets=[]
for pop,ok in s.populations(d):
    for name in ['d14','normal','gc_specificity','d4','wt_brd','ac_timing']:
        sample=d.loc[ok&d[name].notna()]
        if len(sample)>=25:
            group=pd.qcut(sample[name],5,labels=False,duplicates='drop')+1
            sets.append(pd.DataFrame(dict(population=pop,marker=name,id=sample.id,group=group)))
fifths=pd.concat(sets,ignore_index=True)
",local=TRUE,convert=FALSE)
checks$all <- compare_tables(file.path(tables,"all_quintiles.tsv.gz"),reticulate::py_to_r(original$fifths),
                             "all_assignments",keys=c("population","marker","id"))
save_comparison(do.call(rbind,checks),"verification/external/47m.tsv")
