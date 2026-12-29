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
# Reported individual sites and promoter responses were printed
# with seven significant digits. Group means are binary64 except for
# single-precision within-quartile values. Use double t and log
# tolerance 2e-10, and 1e-6 for the three reduced binary32 columns.
for (scope in c("training","holdout","all")) {
  file <- paste0("published_gene_",scope,".tsv.gz")
  x <- new(file)
  y <- old(file)
  stopifnot(identical(x$name,y$name))
  continuous <- names(x)[vapply(x,is.double,TRUE)]
  compare_printed(paste0("29f05_genes_",scope),x,y,"name","%.7g",continuous)
  file <- paste0("published_summary_",scope,".tsv")
  compare_tables(paste0("29f05_summary_",scope),new(file),old(file),c("group","marker"),
             c("mean","median","p10","p90"),atol=2e-10,rtol=2e-12,thresholds=list(mean=0))
  file <- paste0("published_compare_",scope,".tsv")
  compare_tables(paste0("29f06_matched_",scope),new(file),old(file),c("test","mode","marker"),
         c("eff_hi","eff_low","high","low","difference","chr_lower","chr_upper"),
         atol=2e-9,rtol=2e-11,thresholds=list(chr_lower=0,chr_upper=0))
  file <- paste0("normal_H3K27me3_",scope,".tsv")
  compare_tables(paste0("29f07_ranks_",scope),new(file),old(file),c("raw_feature","target"),
             c("rho","low","high"),atol=2e-10,thresholds=list(rho=0,low=0,high=0))
  file <- paste0("normal_H3K27me3_groups_",scope,".tsv")
  compare_tables(paste0("29f07_groups_",scope),new(file),old(file),c("feature","group"),
             c("mean","median","effect"),atol=1e-6,thresholds=list(mean=0,median=0,effect=0))
  file <- paste0("normal_H3K27me3_sites_",scope,".tsv.gz")
  x <- new(file)
  y <- old(file)
  stopifnot(identical(x$landmark,y$landmark))
  continuous <- names(x)[vapply(x,is.double,TRUE)]
  compare_printed(paste0("29f07_sites_",scope),x,y,"landmark","%.7g",continuous)
}
