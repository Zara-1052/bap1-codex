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
ids <- c("definition","fit","mode","scale")
zero <- c("early","adult","interaction","early_low","early_high","adult_low","adult_high","low","high",
     "early_chr_low","early_chr_high","adult_chr_low","adult_chr_high","interaction_chr_low","interaction_chr_high")
thresholds <- setNames(rep(list(0),length(zero)),zero)
# All counts, assignment supports, crossing decisions and sample
# IDs exact. Permit 1e-9 on weighted signals, 1e-8 and 1e-10
# relative on derived t limits, resampled limits and variances.
test <- function(name,key,exact=character(),values=NULL,limit=1e-8,signed=FALSE) {
  x <- new(name)
  y <- old(name)
  if (is.null(values)) values <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(exact,key))
  if (!setequal(names(x),names(y))) print(list(extra=setdiff(names(x),names(y)),missing=setdiff(names(y),names(x))))
  compare_tables(paste0("29x_",sub("[.].*","",name)),x,y,key,values,limit,1e-10,
         thresholds=if(signed)thresholds else list())
}
keep <- c("n_eligible","splits","positive","nchrom","p12_n","adult_n","rep")
for (panel in setdiff(names(labels),"flat")) {
  prefix <- paste0("cross_",panel,"_")
  test(paste0(prefix,"effects.tsv"),c("panel",ids,"contrast"),keep,signed=TRUE)
  test(paste0(prefix,"samples.tsv.gz"),c("panel",ids,"sample"),keep,limit=1e-9)
}
test("cross_direct.tsv",c("panel",ids,"contrast"),keep,signed=TRUE)
test("cross_group_changes.tsv",c("panel",ids,"stage"),limit=1e-9)
test("cross_group_summaries.tsv",c("panel","definition","model","term"),limit=1e-9)
# Native optimizer statistics are recorded alongside those from
# the independent original solver, including unsuccessful attempts.
keys <- c("panel","definition","model")
x <- new("cross_quality.tsv")
y <- old("cross_quality.tsv")
scipy <- Sys.getenv("BAP1_CROSS_REPLAY")
summary <- list()
for (cohort in setdiff(names(labels),"flat")) {
  source <- record(file.path(scipy,"refined"),paste0("cross_",cohort,"_support.tsv"))
  summary[[cohort]] <- source[,.(bfgs_refinements=sum(!bfgs_success,na.rm=TRUE),
           max_refined_gradient=max(0,final_gradient,na.rm=TRUE),max_smd=max(max_smd)),
           by=.(panel,definition,model=method)]
}
metrics <- c("bfgs_refinements","max_refined_gradient","max_smd")
keep <- setdiff(names(y),metrics)
compare_tables("29x08_quality",x[,..keep],y[,..keep],keys,c("min_ess","max_weight",paste0("arm",0:3,"_avg")),1e-9,1e-10)
kept <- c(keys,metrics)
compare_tables("29x08_scipy",rbindlist(summary),y[,..kept],keys,metrics[-1L],1e-12)
a <- record(file.path(reference,"../earlier/cross_first"),"cross_primary_weights.tsv.gz")
b <- old("cross_primary_weights.tsv.gz")
stopifnot(identical(a$landmark,b$landmark),identical(a$method,b$method),identical(a$definition,b$definition))
gap <- max(abs(as.matrix(a[,..four])-as.matrix(b[,..four])))
cat("Largest earlier-to-refined change in original pooled probability",gap,"\n")
stopifnot(gap<1e-7)
for (stem in c("all_plot","all_counts","split_counts")) {
  prefix <- paste0("flat_",stem,"_")
  ids <- c("method","mode","scale")
  counts <- c("n_sites","folds","n_used","ngenome","overlap","p12_n","adult_n","rep","usable","n")
  test(paste0(prefix,"effects.tsv"),c(ids,"contrast"),counts,signed=TRUE)
  test(paste0(prefix,"samples.tsv.gz"),c(ids,"sample"),counts,limit=1e-9)
  test(paste0(prefix,"folds.tsv"),c("method","mode","fold","group"),counts,signed=TRUE)
  test(paste0(prefix,"weights.tsv.gz"),c("method","landmark"),values=four,limit=1e-9)
  test(paste0(prefix,"held.tsv"),c("method","held_pair","group"),counts,limit=1e-9)
  test(paste0(prefix,"exposure.tsv"),c("method","variable"),values=four,limit=1e-9)
}
cat("All study-level outcomes and independent reductions checked.\n")
