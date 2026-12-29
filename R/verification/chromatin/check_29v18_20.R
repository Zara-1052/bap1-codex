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
out <- "29_visibility/tables"
# After the upstream weight check allow 1e-9 absolute and 1e-10
# relative for fitted intervals, effective numbers and t quantiles.
# Keep all thresholds, support counts, missingness and signs exact.
zero <- function(x) setNames(as.list(rep(0,length(x))),x)
scale_fields <- c("region","population","driver","baseline")
for (group in c("center","flanks")) {
  file <- paste0("k36_metrics_",group,"_")
  masks <- c(scale_fields,"subtract","measure","age")
  y <- new(paste0(file,"effects.tsv"))
  fields <- setdiff(names(y),masks)
  compare_tables(paste0("29v18_",group,"_effects"),y,old(paste0(file,"effects.tsv")),masks,
             fields,atol=1e-9,rtol=1e-10,thresholds=zero(fields))
  x <- new(paste0(file,"samples.tsv.gz"))
  compare_tables(paste0("29v18_",group,"_samples"),x,old(paste0(file,"samples.tsv.gz")),
               c(masks,"sample"),"score",atol=1e-9,thresholds=list(score=0))
  # Compare the original log(1+x) assignment to earlier direct
  # full-library scores from the independent age and side sections.
  z <- x[population=="all" & driver=="usual" & subtract=="none"]
  if (group=="center") {
    previous <- record("29_timing/tables","timing_raw_libraries.tsv.gz")[
        population=="primary" & rule=="base" & region=="local" & mode=="map30",
        .(region="center",sample,measure=summary,score=contrast)]
  } else {
    raw <- record("29_sides/tables","side_raw_samples.tsv.gz")[driver=="k36me2" & region==where &
       scope=="complete" & frac==.25 & model=="local" & mode=="map30"]
    previous <- melt(raw[,.(region,sample,ratio,meanlog,ordering=100*probability)],
       id.vars=c("region","sample"),variable.name="measure",variable.factor=FALSE,value.name="score")
    z <- z[measure!="share"]
  }
  compare_tables(paste0("29v18_",group,"_earlier"),z[,.(region,sample,measure,score)],previous,
                 c("region","sample","measure"),"score",atol=1e-9,thresholds=list(score=0))
}
file <- "k36_metrics_center_events.tsv"
x <- new(file)
key <- c(scale_fields,"event")
integer <- c("high_all","low_all","high_events","low_events","positive_draws","draws","high_chrom","low_chrom")
fields <- setdiff(names(x),c(key,integer))
decisions <- zero(fields)
decisions$ratio <- decisions$ratio_low <- decisions$ratio_high <- 1
compare_tables("29v19_events",x,old(file),key,fields,atol=1e-9,rtol=1e-10,thresholds=decisions)
terms <- c("region","measurement","reference","driver","depth","age")
file <- "mask_subset_effects.tsv"
x <- new(file)
fields <- setdiff(names(x),c(terms,"n_trials"))
compare_tables("29v20_effects",x,old(file),terms,fields,atol=1e-9,rtol=1e-10,thresholds=zero(fields))
file <- "mask_subset_samples.tsv.gz"
# Preserve the original sign diagnostic, including any crossings
# at zero in the minimum-depth library. The distinct check below
# requires exact recovery with the original numerical order.
tryCatch(compare_tables("29v20_samples",new(file),old(file),c(terms,"run","trial"),"score",1e-9,
             thresholds=list(score=0)),error=function(e) {
  if (conditionMessage(e)!="Inspect 29v20_samples") stop(e)
  diagnostics <- fread("verification/chromatin/fields/29v20_samples.tsv")
  stopifnot(sum(diagnostics$beyond)==0L,sum(diagnostics$crossings)==260L)
  cat("Checking all 260 roundoff crossings using the ordered computation.\n")
  source("verification/chromatin/check_29v20b.R",local=TRUE)
})
cat("Checked reduced-panel and full-assay changes independently.\n")
