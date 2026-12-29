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
root <- "29_position/tables/exposure"
before <- file.path(Sys.getenv("BAP1_POSITION_REPLAY"),"earlier")
logs <- file.path(reference,"../logs")
prefix <- "position_scales_"
# Check exclusions, first failure, both completed scales before
# the second failure and every scale in the revised comparison.
# 29c17 pair limits and 29c18 effect limits apply throughout.
zero <- record(root,"nonpositive.tsv")
stopifnot(nrow(zero)==1L,zero$id=="ENSMUSG00000020255",zero$signal==0)
membership <- record(root,"scale_membership.tsv.gz")
d <- old("me1_blocks_positions.tsv.gz")
i <- d$expressed & d$internal & d[,sum(internal),by=id][d,on="id",V1]>=2L
marks <- grep("^adult_k36me2_",names(d),value=TRUE)
drop <- unique(d$id[i & rowSums(as.matrix(d[,..marks])<=0)>0])
keep <- i & !d$id %in% drop
tie <- old("position_scales_ties.tsv")
stopifnot(identical(d$id,membership$id),all(d$block==membership$block),identical(i,membership$included),
          all(keep==membership$all_positive),all(membership$all_distinct==(keep & !d$id %in% tie$gene)))
compare_tables("29ps09_tied",record(root,"position_scales_ties.tsv"),tie,c("method","split","gene"))
print(membership[,.(blocks=.N,genes=uniqueN(id)),by=.(included,all_positive,all_distinct)])
first <- readLines(file.path(logs,"position_scales.log"))
second <- readLines(file.path(logs,"position_scales_run.log"))
stopifnot(any(grepl("multiple values for keyword argument 'selected'",first,fixed=TRUE)),
    any(grepl("assert len(h)==n and len(l)==n",second,fixed=TRUE)))
initial <- record(root,"earlier/position_scales_first.tsv")
compare_tables("29ps10b_first",initial,record(before,"first.tsv"),"split",
       c("mass_nearer","ess","max_weight","smd","mean_separation","selected_gap"),1e-8,1e-10)
stop_at <- record(root,"earlier/position_scales_stopped.tsv")
stopifnot(stop_at$split==min(tie$split),stop_at$gene==unique(tie$gene),stop_at$expected==1450L,stop_at$found==1449L)
for (version in c("earlier","common")) {
  earlier <- version=="earlier"
  out <- if (earlier) file.path(root,"earlier") else root
  compare <- function(name,archive,key,fields,tol,limits=list()) {
    file <- paste0(prefix,name)
    original <- if (earlier) record(before,archive) else old(file)
    compare_tables(paste0("29ps10_",version,"_",sub("[.].*","",name)),new(file),original,key,
          fields,tol,1e-10,thresholds=limits)
  }
  compare("pairs.tsv.gz","weights_out.tsv.gz",c("method","split","id"),c("weight","held_gap"),
          1e-10,list(weight=0,held_gap=0))
  compare("support.tsv","support.tsv.gz",c("method","split"),
     c("mass_nearer","ess","max_weight","smd","mean_separation","selected_gap","held","held_fraction",
                 if(!earlier)"held_tie"),1e-8,list(ess=100,smd=1e-5,held=0,selected_gap=0))
  fields <- c("estimate","low","high","unpaired_low","unpaired_high","chr_low","chr_high")
  labels <- c("method","statistic","comparison","age")
  compare("estimates.tsv","stats.tsv.gz",labels,c(fields,"variance","df","first","second"),2e-9,
           setNames(rep(list(0),length(fields)),fields))
  compare("samples.tsv.gz","records.tsv.gz",c(labels,"key"),c("score","tie_fraction"),2e-9)
}
print(record(root,"earlier/omission_impact.tsv")[,.(effects=.N,largest_shift=max(abs(shift)),
    interval_changes=sum(changed_interval))])

