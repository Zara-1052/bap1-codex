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
# A 1e-9 absolute tolerance allows for the original iterative
# matching weights and independently evaluated t quantiles.
# Require exact support, enrollment, sign and interval decisions.
out <- "29_visibility/tables"
fields <- c("family","model","area")
values <- c("ess_upper","ess_lower","upper","lower","difference","chr_low","chr_high")
zero <- function(names) setNames(as.list(rep(0,length(names))),names)
for (branch in c("historical","updated")) {
  if (branch=="historical") {
    file <- "mask_weighted_hidden_first.tsv"
    a <- record("29_visibility/historical",file)
    b <- record(file.path(reference,"../earlier"),file)
  } else {
    file <- "mask_weighted_hidden.tsv"
    a <- new(file)
    b <- old(file)
  }
  compare_tables(paste0("29v08_",branch),a,b,fields,values,1e-9,thresholds=zero(values))
}
impact <- record("29_visibility/historical","draw_impact.tsv")
stopifnot(nrow(impact[empty>0])==1L,impact[empty>0,model]=="holdout_base",
     all(is.na(impact[empty>0,chr_low_first])),all(is.finite(impact$chr_low_current)))
print(impact[empty>0])
for (scope in c("pilot","adult")) {
  file <- paste0("mask_",scope,"_samples.tsv.gz")
  vals <- c("high_per_kb","low_per_kb","high_per_million_spots","low_per_million_spots","ratio")
  compare_tables(paste0("29v09_",scope),new(file),old(file),c(fields,"method","run"),
          vals,atol=1e-9,thresholds=zero(vals))
}
file <- "mask_adult_effects.tsv"
d <- new(file)
vals <- grep("^adult",names(d),value=TRUE)
compare_tables("29v09_effects",d,old(file),c(fields,"method"),vals,1e-9,thresholds=zero(vals))
check <- dcast(d[method %in% c("hard","full","full_minus_hard")],family+model+area~method,value.var="adult")
stopifnot(max(abs(check[,full-hard-full_minus_hard]))<1e-12)
cat("Sign changes from hard to full",sum(sign(check$full)!=sign(check$hard)),"of",nrow(check),"\n")
