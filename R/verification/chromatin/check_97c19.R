source("verification/chromatin/discussion/check_display.R")

root <- "../investigations/polycomb/results"
original <- function(name) read_source(file.path(root,paste0("timing_",name,".tsv.gz")))
r <- fresh("timing_rotations")
p <- original("split")[population=="primary" & rule=="base"]
# Keep 29h's 1e-10 overlap weight and 2e-8 propagated limits.
# Pair assignments, site membership, supports and signs are discrete.
compare_tables("97c19_rotation",r,p[,names(r),with=FALSE],"split",
     c("cut_lo","cut_hi","ess_upper","ess_lower","validation_k36"),atol=2e-8,rtol=2e-10,
     thresholds=list(validation_k36=0))
w <- read_source(file.path(tables,"timing_weights.tsv.gz"))
old <- original("weights")[population=="primary" & rule=="base",.(landmark,upper,lower)]
compare_tables("97c19_weights",w,old,"landmark",c("upper","lower"),atol=1e-10,
    thresholds=list(upper=0,lower=0))
library <- fresh("timing_libraries")
ages <- fresh("timing_ages")
differences <- fresh("timing_interactions")
selected <- function(d,definition) d[population=="primary" & rule=="base" & region=="local" &
      summary=="ratio" & mode==definition]
for (kind in c("plot","raw")) {
  definition <- if(kind=="plot") "plot" else "map30"
  x <- selected(original(paste0(kind,"_libraries")),definition)
  columns <- intersect(names(library),names(x))
  compare_tables(paste0("97c19_libraries_",kind),library[mode==definition,..columns],
      x[,..columns],c("stage","sample"),c("upper","lower","contrast"),atol=2e-8,rtol=2e-10,
      thresholds=list(contrast=0))
  y <- selected(original(paste0(kind,"_effects")),definition)
  test <- rbind(y[,.(stage="P12",n=p12_n,estimate=early,low=early_low,high=early_high)],
                y[,.(stage="adult",n=adult_n,estimate=adult,low=adult_low,high=adult_high)])
  compare_tables(paste0("97c19_ages_",kind),ages[mode==definition,!"mode"],test,"stage",
    c("estimate","low","high"),atol=2e-8,rtol=2e-10,thresholds=list(estimate=0,low=0,high=0))
  compare_tables(paste0("97c19_diff_",kind),differences[mode==definition],
      y[,.(mode,estimate=interaction,low,high)],"mode",c("estimate","low","high"),
      atol=2e-8,rtol=2e-10,thresholds=list(estimate=0,low=0,high=0))
}
a <- ages[mode=="plot" & stage=="P12"]
b <- ages[mode=="plot" & stage=="adult"]
p <- "timing_ages.tsv"
detail <- "These numbers come from plotted heights. The linked raw-fragment figure gives -0.372 and -1.023."
rows <- list(
 claim("K79","P12 ratio change","−0.381",a$estimate,3,p,explanation=detail),
 claim("K79","P12 lower","−0.567",a$low,3,p),
 claim("K79","P12 upper","−0.194",a$high,3,p),
 claim("K80","adult ratio change","−1.039",b$estimate,3,p,explanation=detail),
 claim("K80","adult lower","−1.339",b$low,3,p),
 claim("K80","adult upper","−0.739",b$high,3,p))
save_checks("97c19",do.call(rbind,rows))
print(ages)
stopifnot(grepl("timing_raw.pdf",passage("K86"),fixed=TRUE))

