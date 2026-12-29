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
out <- "29_reference/tables"
a <- readRDS(file.path(out,"external_me3.rds"))
b <- as.data.table(read_parquet(file.path(retained,"external_me3.parquet")))
stopifnot(identical(a$landmark,b$landmark))
# Exact chromosome, eligibility, missing positions and ranks. Allow
# binary64 rounding of medians, logarithms and means only.
continuous <- grep("^P[0-9]+_",names(b),value=TRUE)
individual_ranks <- grep("^P[0-9]+_[0-9]+_(IP_)?range$",continuous,value=TRUE)
continuous <- setdiff(continuous,individual_ranks)
compare_tables("29f04_sites",a,b,"landmark",continuous,atol=3e-14,rtol=1e-14,
               thresholds=setNames(rep(list(0),length(continuous)),continuous))
fields <- c("med_ip","med_input","median_l","p90_l","p99_l")
compare_tables("29f04_reference",new("matlik_reference.tsv"),old("matlik_reference.tsv"),
               c("chrom","label"),fields,atol=3e-14,rtol=1e-14)
support <- new("reference_support.tsv.gz")
stopifnot(identical(a$landmark,support$landmark),all(a$clean5==(support$local==5L)),
          all(a$cleanF==(pmin(support$left,support$right)>=28L)))
print(a[,.(sites=.N,local=sum(clean5),flank=sum(cleanF))])
