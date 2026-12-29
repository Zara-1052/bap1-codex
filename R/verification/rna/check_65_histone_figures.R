# Rscript verification/rna/check_65_histone_figures.R from research/R.
source("verification/rna/overlap_checks.R")
figures <- file.path(dirname(overlap),"figures")
for (key in c("adult","development")) {
  path <- paste0(key,".tsv")
  x <- read_o(path,figures)
  y <- read_o(path,file.path(review,"figures"))
  check(x,y,paste(key,"fixed overlap display"),signed=c("estimate","low","high"))
  expected <- with(x,ifelse(unit=="points",100*(a/b-c/d),
                   log2((a+.5)*(d-c+.5)/((b-a+.5)*(c+.5)))))
  check(x["estimate"],data.frame(estimate=expected),paste(key,"direct display readback"))
  stopifnot(all(x$low<=x$estimate & x$estimate<=x$high))
}
p <- file.path(dirname(placement),"figures")
x <- read_o("expected_counts.tsv",p)
source <- read_o("simulated.tsv",final)
source <- merge(source,read_o("pair_expectations.tsv",final),by=c("study","query","target","n","pairs"))
source <- subset(source,geometry=="fullpeak")
id <- c("study","geometry","query","target")
fields <- c(id,"n","pairs","prefix_expected","legal_expected","low","high")
labels <- function(d) do.call(paste,d[id])
check(x[fields],source[match(labels(x),labels(source)),fields],"legal placement reversal examples",key=id)
reversed <- read_o("changes.tsv",placement)
old <- subset(read_o("pair_expectations.tsv",final),different_group)
expected <- data.frame(old[id],excess_to_deficit=old$pairs>old$prefix_expected & old$pairs<old$legal_expected,
     deficit_to_excess=old$pairs<old$prefix_expected & old$pairs>old$legal_expected)
check(reversed[names(expected)],expected,"all reversal classes",key=id)
stopifnot(all(reversed$excess_to_deficit==reversed$reverses))
for (key in unique(paste(reversed$study,reversed$geometry,sep="_"))) {
  path <- switch(key,S1G_candidate_fullpeak=file.path(archive,"development_candidate.csv"),
       H2AZ_fullpeak=file.path(run_folder,"260818_H2Az_crosswise/fullpeak_spatial/fullpeak_spatial_H2Az_20x20_combined.csv"),
       H2AZ_summit=file.path(run_folder,"260818_H2Az_crosswise/summit_spatial/summit_spatial_H2Az_20x20_combined.csv"))
  ref <- read.csv(path)
  d <- reversed[paste(reversed$study,reversed$geometry,sep="_")==key,]
  i <- match(paste(d$query,d$target),paste(ref$QuerySet,ref$TargetSet))
  check(d[c("old_star","starred_reversal")],data.frame(old_star=ref$padj[i]<.05,
    starred_reversal=ref$padj[i]<.05 & d$reverses),paste(key,"historical printed stars"))
}
# The original figure was drawn from the prior 11-significant-digit
# export. Reapply that boundary to the two means before subtraction.
f <- file.path(dirname(direct),"figures")
odds <- read_o("figure_odds.tsv",f)
check(odds,read_o("figure_odds.tsv",final),"six count-based intervals",atol=1e-12,rtol=5.01e-11)
pairs <- read_o("figure_samples.tsv",f)
displayed <- pairs
displayed$control <- signif(pairs$control,11)
displayed$mutant <- signif(pairs$mutant,11)
displayed$effect <- signif(displayed$mutant-displayed$control,11)
check(displayed,read_o("figure_samples.tsv",final),"24 pair effects at archive export",atol=1e-12,rtol=5.01e-11,
      signed="effect")
check(data.frame(y=round(pairs$effect,3)),data.frame(y=round(displayed$effect,3)),
      "no visible change when using full precision")
# Validate all final render formats in addition to the separate visual review.
for (path in c(file.path(figures,c("adult","development")),file.path(f,"fixed_regions"))) {
  pdf <- paste0(path,".pdf")
  png <- paste0(path,".png")
  svg <- paste0(path,".svg")
  stopifnot(rawToChar(readBin(pdf,"raw",5L))=="%PDF-",file.size(png)>1000L,file.size(svg)>1000L)
  stopifnot(identical(as.integer(readBin(png,"raw",8)),c(137L,80L,78L,71L,13L,10L,26L,10L)))
  stopifnot(any(grepl("<svg",readLines(svg,n=6L))))
}
save_checks("histone_figures")
