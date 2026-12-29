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
source("29_ub_dependence/site_definitions.R")
out <- exposure_root
for (type in c("age_pairs","k36_partitions","checks")) {
  name <- paste0("flat_figure_",type,".tsv")
  keys <- switch(type,age_pairs=c("age","contrast","rep"),k36_partitions="partition",checks="description")
  expected <- old(name)
  compare_tables(paste0("29x10_",type),new(name),expected,keys,setdiff(names(expected),keys),1e-9)
}
d <- new("flat_figure_exposure_points.tsv")
for (label in c("H2AK119ub","H3K36me2")) {
  values <- if (label=="H2AK119ub") {
    input <- old("flat_split_counts_held.tsv")
    dcast(input,held_pair~group,value.var="meanlog")[order(held_pair)]
  } else old("flat_figure_k36_partitions.tsv")[order(partition)]
  y <- as.matrix(values[,..four])
  test <- d[assay==label]
  stopifnot(max(abs(test$y-as.vector(y)))<1e-9,all(test$id==rep(values[[1L]],4L)))
  exposure <- old("flat_split_counts_exposure.tsv")
  primary <- if (label=="H2AK119ub") "ub_d" else "score"
  validation <- if (label=="H2AK119ub") "checked" else "validation"
  for (j in 1:4) {
    observations <- test[arm==four[j]]
    stopifnot(max(abs(observations$chosen-exposure[variable==primary][[four[j]]]))<1e-9,
              max(abs(observations$held-exposure[variable==validation][[four[j]]]))<1e-9)
  }
}
interval <- new("flat_figure_intervals.tsv")
reference_effect <- old("flat_split_counts_effects.tsv")[mode=="map30" & scale=="ratio"]
for (stage in c("P12","adult")) {
  x <- interval[age==stage]
  prefix <- if (stage=="P12") "early" else "adult"
  fields <- paste0(prefix,c("","_low","_high"))
  y <- reference_effect[match(x$contrast,contrast)]
  stopifnot(max(abs(as.matrix(x[,.(estimate,low,high)])-as.matrix(y[,..fields])))<1e-9)
}
for (option in c("","_earlier")) {
  pdf <- paste0("29_ub_dependence/figures/flat",option,".pdf")
  text <- system2("pdftotext",c("-layout",pdf,"-"),stdout=TRUE)
  stopifnot(all(vapply(c("18,384","4,001","-0.38","-0.36","-0.35","-0.26","-0.11","P12","Adult"),
                function(x)any(grepl(x,text,fixed=TRUE)),TRUE)))
}
cat(nrow(d),"exposure observations, all effects and both labels checked.\n")
