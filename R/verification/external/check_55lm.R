# Rscript verification/external/check_55lm.R
# The historical audit used eight significant digits for distances,
# ten for summaries and nine for plot percentages. All caliper IDs,
# markers, denominators and directional decisions must be exact.
source("verification/core/compare.R")
old <- "../reviews/match_audit"
audit <- "55_regulatory/audit"
keys <- list(pairs=c("mode","screen","KR","Ac"),pair_assignments=c("mode","screen","measure"),
       pair_results=c("mode","measure"),marker_overlap=c("early","adult","sex","arm","flag"),
       figure_individual_pairs=c("mode","screen","KR","Ac"))
ev <- list()
for (tag in names(keys)) {
  figure <- tag=="figure_individual_pairs"
  file <- paste0(tag,if (endsWith(tag,"pairs")) ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(if (figure) "55_regulatory/tables" else audit,file))
  y <- read_tsv(file.path(if (figure) "../investigations/regulatory_dna/results" else old,file))
  key <- keys[[tag]]
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  num <- switch(tag,pairs="distance",pair_assignments="value",pair_results=c("estimate","lo","hi"),
          marker_overlap="weighted_positive",figure_individual_pairs=c("KR_F","KR_M","KR_average",
             "Ac_F","Ac_M","Ac_average"))
  limit <- if (tag=="pairs") 5.1e-8 else if (figure) 5.1e-9 else 5.1e-10
  ev[[tag]] <- compare_tables(x,y,tag,key,num,1e-10,limit)
}
err <- read_tsv(file.path(audit,"prediction_review.tsv"))
log <- readLines(file.path(old,"verify.log"))
ids <- grep("^(adult|adulth|p12|p12h) +[0-9]+",log)
prior <- read.table(text=log[ids],col.names=names(err))
ev$prediction <- compare_tables(err,prior,"calibration","target",c("before","after"),5.01e-7)
save_comparison(do.call(rbind,ev),"verification/external/55lm.tsv")
