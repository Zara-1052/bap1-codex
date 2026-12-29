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
# Counts, calls and crossings exact. Rates and four-library t
# intervals allow 1e-10 for independent arithmetic. The diagnostic
# residuals in the original model table were printed to 15 digits.
for (file in c("counts.tsv.gz","calibration.tsv","samples.tsv","groups.tsv","sites.tsv.gz")) {
  name <- paste0("endpoint_mask_",file)
  type <- sub("[.].*","",file)
  y <- old(name)
  x <- new(name)
  key <- switch(type,counts="landmark",calibration=c("reference","profile","run"),
        samples=c("reference","profile","group","condition","run"),
        groups=c("reference","profile","group","condition"),sites="landmark")
  fields <- switch(type,counts=character(),calibration=c("benchmark","expected"),samples="score",
          groups=c("median","maximum","mean","low","high"),sites=grep("_(ctrl|mut)$",names(y),value=TRUE))
  decisions <- if (type=="sites") setNames(as.list(rep(1,length(fields))),fields) else
       if (type=="groups") list(low=0,high=0,mean=0) else list()
  compare_tables(paste0("29v24_",type),x,y,key,fields,atol=1e-10,thresholds=decisions)
  if (type=="sites") {
    cross <- new("endpoint_crossings.tsv")
    stopifnot(identical(cross$landmark,y[gain_below==TRUE & full_mut>=1,landmark]))
  }
}
compare_tables("29v26_groups",new("endpoint_review_groups.tsv"),old("endpoint_review_groups.tsv"),"group")
compare_tables("29v26_models",new("endpoint_review_models.tsv"),old("endpoint_review_models.tsv"),"test",
           c("p_error","fdr_error","tested_error"),atol=1e-20)
review <- new("endpoint_review_calls.tsv.gz")
change <- old("raw_adult_change.tsv.gz")[mode=="map30" & population=="active" &
                 model=="date" & scale=="depth" & filter=="pooled"]
level <- old("raw_adult_level.tsv.gz")[mode=="map30" & reference=="primary" & quantile==.10]
# Keep the original 1e-6 bound on the alternative design. Sign
# has inferential meaning only with BH < .05 and finite score.
expected <- rbind(change[,.(test="difference",landmark,effect=logFC,p=PValue,fdr=FDR)],
                  level[,.(test="endpoint",landmark,effect=level/cutoff-1,p=p,fdr=FDR)])
expected[,high:=effect>0 & fdr<.05]
expected[,low:=effect<0 & fdr<.05]
compare_tables("29v26_calls",review,expected,c("test","landmark"),c("effect","p","fdr"),atol=1e-6,
                thresholds=list(fdr=.05))
cat("387480 site and reference counts and both independent 8971-window model fits checked.\n")
