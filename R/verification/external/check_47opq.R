# Rscript verification/external/check_47opq.R
# Exact membership, splits, intervals, sign counts and exclusions.
# 1e-10 absolute for regression and Student t quantile differences,
# plus one step at nine significant digits in the rounded tables.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
files <- list(signal_validation.tsv.gz=c("P20","P21","P21ratio","P7ratio","P21input","P20inner","P21inner",
                               "P20tss","P20around","P21minus7"),
          second_study_counts.tsv=c("score_low","score_high","ctrl_M","ctrl_H"),
          second_study_members.tsv.gz=character(),
          second_study_effects.tsv=c("delta","se","lo","hi","ctrl","mut","paired_min","paired_max"),
          second_study_libraries.tsv.gz=c("high","low","difference"),
          early_partitions.tsv=paste(rep(c("screen","early","adult"),3),rep(c("mc","hmc","total"),each=3),sep="_"),
          early_partition_contrasts.tsv=c("early_mc","early_hmc","adult_mc","adult_hmc"))
checks <- list()
for (file in names(files)) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  checks[[file]] <- compare_tables(x,y,file,numeric_fields=files[[file]],atol=1e-10,rtol=1e-8)
  if ("lo" %in% names(x)) {
    status <- function(x) as.data.frame(sign(as.matrix(x[c("delta","lo","hi","paired_min","paired_max")])))
    checks$directions <- compare_tables(status(x),status(y),"interval_signs")
  }
}
# Independent confirmation of every gene and reference for all 48
# discovery sets. Source code performs the reference assignment.
Sys.setenv(RESEARCH=normalizePath(".."),WORK=Sys.getenv("BAP1_WORK","/data2/codex/work"),
           REPOS=Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
sys <- reticulate::import("sys",convert=FALSE)
sys$path$insert(0L,normalizePath("../code/core"))
sys$path$insert(0L,normalizePath("../investigations/progression"))
replay <- reticulate::py_run_string("
import check_switch as s
import numpy as np
import pandas as pd
g,r=s.collection()
assignment=[]
for num,choices in enumerate(s.product([0,1],repeat=4)):
    i=np.array(choices)+np.arange(0,8,2)
    screen=r[:,i[2:]].mean(axis=1)-r[:,i[:2]].mean(axis=1)
    for threshold in (0,.5,1):
        mask=(screen[:,0]<-threshold)&(screen[:,1]>threshold)
        x=pd.DataFrame(dict(id=g.id,split=num,cut=threshold,selected=mask))
        for name in ['P20','P21ratio','P7ratio','P21input']:
            low,high=s.high_low(g[name].values,mask)
            x[name]=np.select([high,low,mask],['high','low','middle'],default='outside')
        assignment.append(x)
all_sets=pd.concat(assignment,ignore_index=True)
",local=FALSE,convert=FALSE)
checks$all <- compare_tables(file.path(tables,"early_half_members.tsv.gz"),
                             reticulate::py_to_r(replay$all_sets),"early_sets")
save_comparison(do.call(rbind,checks),"verification/external/47opq.tsv")
# The two-decimal lower end in the source prose is a rounding slip.
early <- read_tsv(file.path(tables,"early_partition_contrasts.tsv"))
primary <- subset(early,cut==.5 & reference=="P20")
range_row <- function(field,reported) {
  x <- primary[[field]]
  selected <- c(which.min(x),which.max(x))
  data.frame(metric=field,bound=c("low","high"),split=primary$split[selected],reported=reported,
             recomputed=x[selected],rounded=round(x[selected],2),agrees=round(x[selected],2)==reported)
}
ranges <- rbind(range_row("adult_mc",c(2.89,3.24)),range_row("adult_hmc",c(-1.75,-1.61)))
print(ranges)
write_precise(ranges,"verification/external/47q_written_ranges.tsv")
