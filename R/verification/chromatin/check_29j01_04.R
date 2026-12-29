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
source("shared/measurements.R")
out <- "29_joint/tables"
# Exact IDs, tertiles, integer events and threshold classifications.
# Quartile arithmetic allows binary64 interpolation differences.
# Source group means on binary32 allow 1e-6. Cholesky and logistic
# results use the previously declared bounds in 29d and 29e.
compare_tables("29j01_cuts",new("joint_thresholds.tsv"),old("joint_thresholds.tsv"),"prob",
      c("e_me3_d","k36me2_d"),atol=2e-14)
for (scope in c("training","holdout","all")) {
  tag <- paste0("29j_",scope,"_")
  compare_tables(paste0(tag,"medians"),new("joint_medians.tsv"),old(paste0("joint_medians_",scope,".tsv")),
                 "track","reference_median",atol=2e-14)
  compare_tables(paste0(tag,"refs"),new("joint_references.tsv"),old(paste0("joint_references_",scope,".tsv")),
                 c("group","quantile"),"threshold",atol=2e-14)
  name <- function(type,ext=".tsv") paste0("joint_",type,"_",scope,ext)
  compare_tables(paste0(tag,"levels"),new(name("levels")),old(name("levels")),
                 c("group","reference","q"),"cut",atol=2e-14)
  groups <- new(name("groups"))
  fields <- names(groups)[seq(match("q10",names(groups)),ncol(groups))]
  compare_tables(paste0(tag,"groups"),groups,old(name("groups")),"group",fields,atol=1e-6,
                 thresholds=setNames(rep(list(0),length(fields)),fields))
  x <- new(name("sites",".tsv.gz"))
  y <- old(name("sites",".tsv.gz"))
  stopifnot(identical(x$landmark,y$landmark))
  compare_printed(paste0(tag,"sites"),x,y,"landmark","%.8g",names(x)[vapply(x,is.double,TRUE)])
  keys <- c("test","mode")
  for (category in c("support","weights","balance","summary","effects","ratio","samples")) {
    file <- name(category,".tsv.gz")
    a <- new(file)
    b <- old(file)
    if (category=="support") {
      if ("reason" %in% names(a)) {
        why <- merge(a[!is.na(reason),.(test,mode,native=reason)],
                     b[!is.na(reason),.(test,mode,previous=reason)],by=keys,all=TRUE)
        write_precise(why,file.path("verification/chromatin/fields",paste0(tag,"diagnostics.tsv")))
        a[,reason:=!is.na(reason)]
        b[,reason:=!is.na(reason)]
      }
    }
    identifiers <- c(keys,switch(category,weights="landmark",balance="feature",effects="feature",summary="feature",
                                  ratio="window",samples=c("window","track"),NULL))
    continuous <- setdiff(names(a)[vapply(a,is.numeric,TRUE)],c("n_high","n_low","n_hi","n_lo","positive"))
    checks <- list(chr_lower=0,chr_upper=0,ratio_low=0,ratio_high=0,ratioD=0,w_high=0,w_low=0)
    compare_tables(paste0(tag,category),a,b,identifiers,continuous,
                   atol=if (category=="weights") 1e-10 else 2e-8,thresholds=checks)
  }
  compare_tables(paste0(tag,"models"),new(name("model")),old(name("model")),c("model","outcome"),
                 c("q2","rho","mae"),atol=2e-11,thresholds=list(q2=0,rho=0))
  chrom <- name("model_chrom")
  a <- new(chrom)
  b <- old(chrom)
  # Target-only sums in the chromosome table were reduced at
  # single precision. The original per-chromosome SSE was double.
  compare_tables(paste0(tag,"contributions"),a[,.(model,outcome,chrom,n,sse)],b[,.(model,outcome,chrom,n,sse)],
                 c("model","outcome","chrom"),"sse",atol=2e-11,rtol=2e-12)
  compare_tables(paste0(tag,"binary32_sums"),a[,!"sse"],b[,!"sse"],c("model","outcome","chrom"),
            c("sst","sum","ss"),atol=1e-5,rtol=2e-6)
}
