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
out <- "29_me1_prediction/tables"
path <- file.path(Sys.getenv("BAP1_MP_REPLAY"),"paper")
# Original 29b plotting track summaries and the four-site K36
# handoff used short float32 text. Require the exact source bit
# pattern after decoding. Other measurements use 1e-9 absolute
# for models and 1e-10 for log values, thresholds and intervals.
source("shared/measurements.R")
single <- c("e_me3_d","me3_d","k36me2_d","k36me3_d","ac_d","ub_d","k27me1_d","atac_d",
            "ring_d","mc_d","hmc_d","sum_d","k36_all6","k36_median")
check <- function(name,key,exact=character(),native=FALSE,limit=1e-10) {
  x <- new(name)
  y <- record(path,name)
  tag <- paste0("29mp_",sub("[.].*","",name))
  if (!native) {
    before <- old(name)
    compare_tables(paste0(tag,"_source"),y,before,key)
  }
  tracks <- intersect(single,names(x))
  if (length(tracks)) {
    raw <- rbindlist(lapply(tracks,function(field)data.table(field=field,gap=max(abs(x[[field]]-y[[field]]),na.rm=TRUE))))
    write_precise(raw,file.path("verification/chromatin/fields",paste0(tag,"_float32.tsv")))
    x[,(tracks):=lapply(.SD,float32),.SDcols=tracks]
    y[,(tracks):=lapply(.SD,float32),.SDcols=tracks]
  }
  metrics <- setdiff(names(y)[vapply(y,is.double,TRUE)],c(key,exact,tracks,
               "start","end","center","to_tss","locus_tss","tss_dist","tss_dist_coding",
               "ext_ac_P60","ctrl_total","mut_total","gene_bp","retained_bp","depth","rep","pairs"))
  compare_tables(tag,x,y,key,metrics,limit,1e-12,
      thresholds=list(logFC=0,FDR=.05,me3_FDR=.05,endpoint_fdr=.05,k36_all6=0,log_change=0))
}
check("paper_site_candidates.tsv","landmark")
check("paper_site_contacts.tsv",c("landmark","interaction_ID"))
for (mark in c("early","adult","ac","me1","normal","ub")) {
  check(paste0("paper_site_samples_",mark,".tsv.gz"),c("landmark","mode","area","sample"),native=mark=="ub")
  check(paste0("paper_sites_",mark,".tsv"),"landmark",native=mark=="ub")
}
for (phase in c("initial","all")) {
  prefix <- paste0("paper_profile_",phase,"_")
  check(paste0(prefix,"genes.tsv"),"id",native=phase=="all",limit=1e-9)
  check(paste0(prefix,"candidates.tsv"),"landmark",native=phase=="all")
  check(paste0(prefix,"counts.tsv"),c("locus","group"),native=phase=="all")
}
