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
out <- "29_gene_links/tables"
# Recover all nine digits at the source export. Compare regression
# and jackknife quantities to 5e-10 plus 5e-11 relative. The R
# projection uses QR and the source used GELSY. Both see the same
# full-rank covariates. Keep all slope, interval and omission signs.
for (scope in c("training","holdout","all")) {
  prefix <- paste0("scales_",scope)
  name <- paste0(prefix,"_observations.tsv.gz")
  x <- new(name)
  y <- old(name)
  stopifnot(identical(x$landmark,y$landmark))
  fields <- setdiff(names(x),c("definition","landmark","chrom","center","name","ensembl"))
  compare_printed(paste0("29g05_",scope),x,y,c("definition","landmark"),"%.9g",fields)
  name <- paste0(prefix,".tsv")
  key <- c("definition","mark","mode","target","effect")
  fields <- setdiff(names(new(name)),c(key,"n","nchrom"))
  compare_tables(paste0("29g06_",scope),new(name),old(name),key,fields,
         atol=5e-10,rtol=5e-11,thresholds=list(slope=0,lo=0,hi=0,omit_low=0,omit_high=0))
}
print(new("scales_all.tsv")[mode=="local" & mark=="k36me2" & target %in% c("me3_d","rna_outcome") &
        effect %in% c("broad_corr","extra_corr"),.(definition,target,effect,n,slope,lo,hi)])
