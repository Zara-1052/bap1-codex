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
out <- "29_position/tables/exposure"
# Use 29c17 mass limits and 29c18 model limits. Counts, ties,
# assignments, cohort IDs and signed effect decisions are exact.
check <- function(field,keys,continuous,absolute=2e-9,limits=list()) {
  suffix <- if (grepl("samples|pairs",field)) ".tsv.gz" else ".tsv"
  file <- paste0("position_",field,suffix)
  compare_tables(paste0("29ps_",field),new(file),old(file),keys,continuous,absolute,1e-10,limits)
}
check("components_agreement",c("method","choice"),c("usual_mass","alternative_mass"),1e-10)
check("components_held",c("method","scale","split"),c("selected","control","verified","weighted_positive","weighted_opposite"),
       1e-9,list(selected=0,verified=0))
key <- c("method","part","statistic","age")
effects <- c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high")
values <- c(effects,"df","variance","first","second")
limits <- setNames(rep(list(0),length(effects)),effects)
check("components_summary",key,values,2e-9,limits)
check("components_samples",c(key,"key"),"level")
# Recover the entire endpoint-switch table from archived choices.
positions <- old("position_scales_pairs.tsv.gz")
base <- positions[method=="usual"]
others <- positions[method!="usual"]
common <- base[others,on=c("split","id")]
expected <- common[,.(method=i.method,id,split,old_high=high,old_low=low,high=i.high,low=i.low,
                   before=weight/36,after=i.weight/36)]
expected[,choice:=fcase(high==old_high & low==old_low,"same",high==old_high,"new_low",
     low==old_low,"new_high",high==old_low & low==old_high,"reversed",default="new_both")]
compare_tables("29ps12_switches",new("pair_changes.tsv.gz"),expected,c("id","split","method"),
    c("before","after"),1e-10)
key <- c("method","split")
check("spacing_inputs",key,c("maximum","minimum","amp_ctrl","amp_mut","min_change","max_change"),1e-10)
check("spacing_ties",c(key,"id"),character(),0)
check("spacing_pairs",c("rule","split","id"),"weight",1e-10,list(weight=0))
check("spacing_support",c("rule","split"),
       c("verified_signal","verified_percentile","mass_nearer","ess","max_weight","smd","mean_separation"),
       1e-8,list(ess=100,smd=1e-5))
key <- c("part","metric","age")
check("spacing_samples",c(key,"sample"),"level")
check("spacing_effects",key,values,2e-9,limits)

