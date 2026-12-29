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
source("29_k36_context/context_design.R")
out <- context_root
scratch <- Sys.getenv("BAP1_CONTEXT_REPLAY")
proof <- "verification/chromatin"
key <- c("definition","method","split")
prefix <- "k36_overlap_"
# Use the 29x03 refined moment limits (1e-9 probability,
# 1e-10 relative for effective sizes), with exact arms, roles
# and support. Compare native optimizer status separately.
support <- paste0(prefix,"support.tsv")
ref <- old(support)
actual <- new(support)
solver <- record(scratch,support)
diagnostics <- c("iterations","status","message","max_smd","bfgs_success","bfgs_status",
                 "bfgs_message","n_refine","final_gradient","max_weight_change")
fixed <- setdiff(names(ref),diagnostics)
values <- c("p25","p75","minimum_ess","maximum_weight","dual_value")
compare_tables("29kc03_solver",solver,ref,key,c(values,"max_smd","final_gradient","max_weight_change"),1e-10,1e-12)
compare_tables("29kc03_fits",actual[,..fixed],ref[,..fixed],key,values,1e-9,1e-10,
               thresholds=list(minimum_ess=40,maximum_weight=.35))
stopifnot(all(actual$max_smd<1e-6),all(ref$max_smd<1e-6))
fields <- c(key,diagnostics)
both <- merge(actual[,..fields],ref[,..fields],by=key,suffixes=c("_R","_SciPy"))
write_precise(both,file.path(proof,"29kc03_optimizer_comparison.tsv.gz"))
check <- function(tag,file,key,values,atol=1e-9,rtol=1e-10,thresholds=list()){
  name <- paste0(prefix,file)
  compare_tables(paste0("29kc",tag),new(name),old(name),key,values,atol,rtol,thresholds)
}
check("03_fail","unsupported.tsv",key,character())
check("03_held","held.tsv",key,c("p25","p75","rest","above","gap"))
check("03_groups","groups.tsv.gz",c(key,"group"),c("p25","p75","ess",features))
check("03_first","first.tsv.gz",c("definition","landmark"),c("score","baseline","validation","P21_k36","P21_k27"))
check("03_weights","weights.tsv.gz",c("definition","method","landmark"),context_arms,1e-9,0,
      setNames(rep(list(0),4L),context_arms))
captured <- record(scratch,"captured.tsv")
observed <- readRDS(file.path(out,"assignment_history.rds"))
observed[,match_id:=captured[observed,on=key,which=TRUE]]
stopifnot(!anyNA(observed$match_id),!anyDuplicated(captured,by=key))
rows <- observed[,{
   i <- captured$index[match_id[1L]]
   stem <- file.path(scratch,as.character(i))
   pos <- readBin(paste0(stem,".index"),integer(),size=4L,n=.N+1L,endian="little")+1L
   expected <- readBin(paste0(stem,".group"),integer(),size=1L,n=.N+1L)
   target <- readBin(paste0(stem,".weight"),numeric(),size=8L,n=.N+1L,endian="little")
   stopifnot(length(pos)==.N,length(expected)==.N,length(target)==.N,
             all(pos==position),all(expected==group),all(mass>0),all(target>0))
   list(source_index=i,rows=.N,max_error=max(abs(mass-target)))
},by=key]
print(rows[,.(fits=.N,n=sum(rows),worst=max(max_error))])
write_precise(rows,file.path(proof,"29kc03_assignments.tsv"))
stopifnot(nrow(rows)==nrow(captured),max(rows$max_error)<1e-9)
check("04_flags","context.tsv","landmark",c("P21_H3K27me3_adj","P21_H3K36me2_adj"),1e-10,0)
# Estimates and intervals use 1e-8 from 29mr03. Exact signs
# of all confidence limits and ratio crossings are required.
ids <- c("definition","method","outcome","mode","scale","contrast")
limits <- c("low","high","chr_low","chr_high","unpaired_low","unpaired_high")
check("05_results","effects.tsv",ids,c("estimate","variance","df",limits,"first","second"),
      1e-8,0,setNames(rep(list(0),length(limits)),limits))
check("05_samples","libraries.tsv.gz",c(ids,"sample"),"log_level",1e-9,0)
rates <- c(paste0(rep(c("high","low"),each=4L),"_",c("ess","event_ess","fraction","max_event_fraction")),
    "diff","min_without","max_without","ratio","chr_diff_low","chr_diff_high","ratio_low","ratio_high")
check("05_rates","events.tsv",c("definition","method","group","event"),rates,1e-8,1e-10,
      list(chr_diff_low=0,chr_diff_high=0,ratio_low=1,ratio_high=1))

