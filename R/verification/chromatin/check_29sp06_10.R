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
out <- "29_specificity/tables"
source("shared/measurements.R")
# Float32 reductions in the per-track tables were printed with
# the native single-precision formatter. Decode to that precision
# for exact comparison, including the conditional median.
for (type in c("profiles","gene_checks")) {
  file <- paste0("specificity_",type,".tsv")
  x <- new(file)
  y <- old(file)
  fields <- if (type=="profiles") c("avg","median") else c("body","TSS","last10","first10")
  for (k in fields) y[,(k):=float32(y[[k]])]
  key <- if (type=="profiles") c("track","cohort","part") else "track"
  compare_tables(paste0("29sp06_",type),x,y,key,intersect("rho_expression",names(y)),atol=1e-12)
}
# Allow 1e-10 for double-precision correlations, t quantiles and
# normalization. Require every count, label and unavailable bound.
keys <- list(quiet_corr=c("set","mark","stat"),quiet_gradient=c("set","condition","selection_half","decile"),
             site_effects="landmark",reference=c("reference","select","quantile"),
             pairs=c("select","pair"),admixture=c("reference","select","quantile","scale","group"))
for (item in names(keys)) {
  file <- paste0("specificity_",item,if (item=="admixture") ".tsv.gz" else ".tsv")
  x <- new(file)
  y <- old(file)
  continuous <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(keys[[item]],"n","center","n_ref","positive_pairs"))
  compare_tables(paste0("29sp07_",item),x,y,keys[[item]],continuous,atol=1e-10,
      thresholds=list(remaining=0,low=0,high=0,rho=0,r=0,held_me3=0))
}
keys <- list(regions=c("landmark","part"),rho=c("K36_track","K27_track"),
     validation=c("group","cohort"),libraries=c("cohort","assay","mark","group","index"),
     ratios=c("cohort","assay","mark","group"),control=c("cohort","mark","group"))
for (release in c("P21","both","all")) for (name in names(keys)) {
  file <- paste0("laas_",release,"_",name,".tsv.gz")
  x <- new(file)
  y <- old(file)
  continuous <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c("start","end","n","n_read_max","n_chr",
         "n_ref","n_libraries","index"))
  compare_tables(paste0("29sp09_",release,"_",name),x,y,keys[[name]],continuous,atol=1e-10,
      thresholds=list(rho=0,ratio=1,relative=1,chrom_low=1,chrom_high=1))
}
cat("All reference comparisons passed.\n")
