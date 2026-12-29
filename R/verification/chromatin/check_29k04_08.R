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
out <- "29_k36/tables/legacy"
paths <- new("old_paths.tsv")
compare_tables("29k04_sources",paths,old("old_paths.tsv"),"key")
peaks <- new("nominated_peaks.tsv.gz")
# Lab scores were written with 15 significant digits. Nomination
# requires an exact symbol, peak number and FDR decision.
for (id in c("me2","me3")) {
  archived <- fread(paths[key==paste0(id,"gene"),path])
  columns <- c("fold","fdr","n_peaks")
  setnames(archived,paste0(id,"_",columns),columns)
  compare_tables(paste0("29k04_",id),peaks[mark==id,.(gene,fold,fdr,n_peaks)],
    archived[,.(gene,fold,fdr,n_peaks)],"gene",c("fold","fdr"),rtol=2e-14,thresholds=list(fold=0,fdr=.05))
}
checks <- new("peak_sizes.tsv")
stopifnot(identical(checks$wide,c(438L,0L)),identical(checks$max,c(1114L,401L)),!sum(checks$inconsistent))
log <- readLines("../investigations/polycomb/logs/legacy.log")
stopifnot(any(grepl("assert p.width.eq(401).all()",log,fixed=TRUE)))
print(checks)
# Normal-CDF tails differ slightly between scipy and pnorm. Preserve
# relative precision even below 10^-160. No absolute slack on p values.
a <- new("old_boundary.tsv")
b <- old("old_boundary.tsv")
compare_tables("29k05_boundaries",a,b,c("which","edge"),
       c("median","mean","p25","p75","legacy_mann_whitney"),rtol=5e-12)
print(new("boundary_changes.tsv")[,.(which,edge,n_change,median_change)])
compare_tables("29k06_denominators",new("old_corr_n.tsv"),old("old_corr_n.tsv"),"index")
a <- new("correlations.tsv")
b <- fread(paths[key=="correlations",path])
stopifnot(identical(names(b)[-1L],b$variable))
setnames(b,names(a))
b[,index:=a$index]
compare_tables("29k06_ranks",a,b,"index",names(a)[-1L],atol=2e-13)
a <- new("combined_profile.tsv")
b <- fread(paths[key=="profile",path])
compare_tables("29k06_profile",a,b,"gene",names(a)[vapply(a,is.double,TRUE)],
               atol=1e-15,rtol=2e-14,thresholds=list(me2_fold=0,me3_fold=0,me2_fdr=.05,me3_fdr=.05))
# The re-estimated Wald intervals depend on the final IRLS step;
# require agreement to 2e-7 relative in both fitted implementations.
a <- new("old_recovered_model.tsv")
compare_tables("29k07_logit",a,old("old_recovered_model.tsv"),"term",
                c("estimate","or_recalc","archived_or","lower","upper"),atol=1e-9,rtol=2e-7,
                thresholds=list(estimate=0,lower=1,upper=1))
original <- readRDS(file.path(out,"classification_fits.rds"))$six
coefs <- coef(original)[-1]
ci <- confint.default(original)[-1,,drop=FALSE]
lab <- fread(paths[key=="logistic",path])
calculated <- data.table(term=names(coefs),estimate=coefs,or=exp(coefs),or_lower=exp(ci[,1]),
             or_upper=exp(ci[,2]),p_value=summary(original)$coefficients[-1L,"Pr(>|z|)"])
compare_tables("29k07_lab",calculated,lab[,names(calculated),with=FALSE],"term",names(calculated)[-1L],
               atol=2e-11,rtol=1e-9,thresholds=list(p_value=.05,estimate=0))
a <- new("old_hyper_overlaps.tsv")
compare_tables("29k07_labels",a,old("old_hyper_overlaps.tsv"),setdiff(names(a),"n"))
for (name in c("old_pairs","old_profile")) {
  f <- paste0(name,".tsv.gz")
  x <- new(f)
  y <- old(f)
  stopifnot(identical(x$gene,y$gene))
  continuous <- grep("diff|ratio|[Ff]old|fdr|FDR",names(x),value=TRUE)
  compare_tables(paste0("29k08_",name),x,y,"gene",continuous,atol=2e-16,rtol=2e-14,
                 thresholds=list(me2_fdr=.05,me3_fdr=.05,mc_diff=0,hmc_diff=0))
}
