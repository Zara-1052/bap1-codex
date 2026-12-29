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
out <- "29_gene_links/tables"
# The same rank, pooled support, fitted weight and outcome bounds
# apply as in 29e and 29k13. Signs on intervals and every discrete
# decision are checked separately. For the within-gene direct mean
# and chromosome quantiles allow 2e-12 from reordering double sums.
for (scope in c("training","holdout","all")) {
  prefix <- paste0("genelink_",scope,"_")
  tag <- paste0("29g01_",scope)
  name <- paste0(prefix,"sites.tsv.gz")
  a <- new(name)
  b <- old(name)
  stopifnot(identical(a$landmark,b$landmark))
  marks <- c("me3_d","k36me2_d","k36me3_d","ac_d","ub_d")
  b[,(marks):=lapply(.SD,float32),.SDcols=marks]
  compare_tables(tag,a,b,"landmark",c("wb_base","wb_start","wb_test_d","te_d","pos","Fold","pc_d"),
                 atol=2e-12,rtol=2e-13,thresholds=list(wb_base=100,wb_test_d=0,te_d=0))
  k <- c("definition","score","mode")
  name <- paste0(prefix,"support.tsv.gz")
  a <- new(name)
  b <- old(name)
  compare_tables(paste0("29g02_",scope),a[,!"reason"],b[,!"reason"],k,
      c("ess_high","ess_low","max_high","max_low"),atol=2e-8,rtol=2e-10)
  if (any(!a$success)) {
    reasons <- merge(a[success==FALSE],b[success==FALSE],by=k,suffixes=c("_R","_source"))
    fields <- c(k,"reason_R","reason_source")
    write_precise(reasons[,..fields],file.path("verification/chromatin/fields",paste0("29g02_",scope,"_failed.tsv")))
    print(reasons[,.N,by=.(reason_R,reason_source)])
  }
  name <- paste0(prefix,"weights.tsv.gz")
  a <- new(name)
  b <- old(name)
  stopifnot(identical(a$landmark,b$landmark))
  compare_tables(paste0("29g02_",scope,"_weights"),a,b,c(k,"ensembl"),c("w_high","w_low"),atol=1e-10,
                 thresholds=list(w_high=0,w_low=0))
  name <- paste0(prefix,"effects.tsv.gz")
  compare_tables(paste0("29g03_",scope,"_effects"),new(name),old(name),c(k,"feature"),
             c("high","low","difference","chr_low","chr_high"),atol=2e-8,rtol=2e-10,
             thresholds=list(chr_low=0,chr_high=0))
  name <- paste0(prefix,"libraries.tsv.gz")
  compare_tables(paste0("29g03_",scope,"_libraries"),new(name),old(name),c(k,"feature"),
       c("estimate","lower","upper","minimum","maximum","ratioD","ratio_se","ratio_low","ratio_high"),
       atol=2e-8,rtol=2e-10,thresholds=list(estimate=0,lower=0,upper=0,ratioD=0,ratio_low=0,ratio_high=0))

  prefix <- paste0("within_gene_",scope)
  name <- paste0(prefix,"_pairs.tsv.gz")
  a <- new(name)
  b <- old(name)
  fields <- setdiff(names(a),c("chrom","gene","distance","high_id","low_id","mark","turn"))
  compare_tables(paste0("29g04_",scope,"_pairs"),a,b,c("mark","turn","gene"),fields,atol=2e-12,
       thresholds=c(setNames(rep(list(0),length(setdiff(fields,c("ub_d","ac_d")))),
                            setdiff(fields,c("ub_d","ac_d"))),list(ub_d=c(-.3,0,.3),ac_d=c(-.6,0,.6))))
  name <- paste0(prefix,".tsv")
  compare_tables(paste0("29g04_",scope),new(name),old(name),c("mark","turn","subset","feature"),
                c("mean","lo","hi"),atol=2e-12,thresholds=list(mean=0,lo=0,hi=0))
}
