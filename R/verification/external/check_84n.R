# Rscript verification/external/check_84n.R
# Recheck the two-decimal headline values and identify any ambiguity
# between the display from the printed log and a one-step rounding.
here <- "84_spatial_recount/tables"
x <- read.delim(file.path(here,"core_chemistry.tsv"))
d <- read.delim(file.path(here,"CAC_scales.tsv"),colClasses="character")
scaled <- subset(d,variant=="rank_plot_multipliers")
rank <- subset(d,variant=="rank")
written <- readLines("../reviews/synthesis_recount/README.md")
prior <- readLines("../reviews/synthesis_recount/logs/refit_final.log")
stopifnot(any(grepl("to +0.28 using percentile groups",written,fixed=TRUE)),
          any(grepl("^rank +0[.]275 +2[.]378",prior)),rank$from_log=="+0.28",
          rank$direct=="+0.27",scaled$direct=="+0.28")
summary <- readLines("../SYNTHESIS.md")
stopifnot(any(grepl("14.01 comes from 5mCG",summary,fixed=TRUE)))
m <- x[match(c("KR","Ac","KR_vs_Ac"),x$comparison), ]
stopifnot(all(round(m$change_adult_H[1:2],2)==c(-2.24,-1.46)),
          all(round(m$change_adult_share[1:2],2)==c(.80,-5.83)),
          round(m$change_adult_T[3],2)== -14.81,round(m$change_adult_M[3],2)== -14.01,
          max(abs(m[1,-1]-m[2,-1]-m[3,-1]))<1e-10)
print(m)
print(d)
cat("All selected chemical accounting values and both rounding routes checked\n")
