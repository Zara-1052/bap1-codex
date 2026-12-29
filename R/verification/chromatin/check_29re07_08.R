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
source("verification/chromatin/three_marks.R")
# The released R output for confirmed genes was formatted before
# the Python site join. Allow 1e-9 absolute for the RNA log values,
# with exact keys, direction flags, missingness, decisions and group status.
fields <- list(logFC=0,FDR=.05,endpoint_fdr=.05,
               early_genotype_q=.05,adult_genotype_q=.05,genotype_age_interaction_q=.05,
               early_genotype_change=0,adult_genotype_change=0,genotype_age_interaction_change=0)
for (phase in c("initial","ub")) {
  name <- paste0("residue_genes_",phase,"_locations.tsv")
  d <- new(name)
  y <- re_old(name)
  stopifnot(identical(d$landmark,y$landmark),sum(d$at_701)==701L,
          sum(d$confirmed=="higher")==44L,sum(d$confirmed=="lower")==7L)
  columns <- re_numeric(y)
  limits <- c(fields,re_zero(grep("_delta$",columns,value=TRUE)))
  re_compare(paste0("29re07_",phase),name,c("landmark","ensembl","id10"),columns,thresholds=limits)
  print(d[,.(n=.N,negative=sum(adult_genotype_negative),down=sum(adult_genotype_down),
       gain=sum(gain),below=sum(below),at_701=sum(at_701)),by=.(selected=confirmed=="higher")])
}
cat("Original and new direct-count release, all 760 records checked.\n")
