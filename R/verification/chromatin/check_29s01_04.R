source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/compare_29s.R")
key <- new("side_measures.tsv.gz")[,.(landmark,chrom,center)]
compare_tables("29s01_keys",key,record(side_directory,"sites.tsv"),"landmark")
full <- new("eligibility.tsv.gz")
eligible <- fread("29_coding/tables/flank_support.tsv.gz")
stopifnot(identical(full[admit==TRUE,landmark],key$landmark))
for (band in c("inner","near","outer")) for (label in c("left","right")) {
  flank <- eligible[region==band & side==label]
  stopifnot(all(full[[paste(band,label,sep="_")]]==flank$valid[match(full$landmark,flank$landmark)]))
}
side_check("29s01_measures","side_measures.tsv.gz","landmark",exact="center",atol=1e-12,rtol=0)
panels <- readRDS(file.path(out,"k36_panels.rds"))
for (band in names(panels)) {
  y <- panels[[band]]
  x <- readBin(file.path(side_directory,paste0(band,".bin")),"double",n=length(y),endian="little")
  cat(band,length(y),"measurements, maximum error",max(abs(as.vector(y)-x)),"\n")
  stopifnot(identical(rownames(y),key$landmark),identical(as.vector(y),x))
}
for (series in c("response","refit")) {
  tag <- if (series=="response") "29s02" else "29s04"
  prefix <- if (series=="response") "side" else "side_refit"
  fields <- if (series=="response") side_keys else c("scope",side_keys)
  check_splits(prefix,series,tag)
  side_check(paste0(tag,"_support"),paste0(prefix,"_support.tsv.gz"),c(fields,"split"),
             c("n_sites","used","right"),"holdout")
  side_check(paste0(tag,"_weights"),paste0(prefix,"_weights.tsv.gz"),c(fields,"landmark"),
             signs=c("left","right"),rtol=0)
}
side_check("29s03_effects","side_effects.tsv",c(side_keys,"where","measure"),
            c("adult_n","p12_n"),effect_limits)
side_check("29s03_samples","side_libraries.tsv.gz",c(side_keys,"where","measure","age","track"),
            signs="readout")
compare_tables("29s04_positions",new("side_refit_positions.tsv.gz"),old("side_refit_positions.tsv.gz"),"landmark")
side_check("29s04_groups","side_refit_groups.tsv",c("scope","region"),c("n","n_eligible","fits"))
x <- new("side_weights.tsv.gz")[driver=="k36me2" & model=="local" & frac==.25]
y <- new("side_refit_weights.tsv.gz")[scope=="complete"][,scope:=NULL]
compare_tables("29s04_internal",x,y,c(side_keys,"landmark"))

