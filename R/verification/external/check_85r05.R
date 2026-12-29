# Rscript verification/external/check_85r05.R
# Use 1e-9 points for all unrounded forecasts and 1e-11 on inputs.
# Use the same 80h tolerances on test losses and Q². Check each
# direction, chromosome win and interval decision exactly.
source("verification/external/region_review.R")
source("85_region_review/independent_models.R")
grid <- disjoint_outcomes(review_design(TRUE))
tests <- list()
total <- 0L
for (setting in c("standard","remove_K36")) for (cohort in c("all","local")) {
  spec <- pilot_models(setting=="remove_K36")
  z <- region_cohort(grid,cohort,spec$fields,spec$targets)
  label <- paste("disjoint",setting,cohort,sep="_")
  ref <- captured(paste("disjoint",length(spec$targets),nrow(z),sep="_"),forecasts)
  model <- readRDS(file.path(review_fits,paste0(label,".rds")))
  x <- z[c("chrom","start",spec$targets)]
  tests[[label]] <- compare_tables(x,ref[names(x)],label,NULL,spec$targets,1e-11)
  y <- ref[setdiff(names(ref),names(x))]
  estimate <- matrix(NA_real_,nrow(y),ncol(y),dimnames=list(NULL,names(y)))
  for (chr in autosomes) {
    i <- z$chrom==chr
    fit <- predict_centers(as.matrix(z[i,spec$fields]),model[[chr]])
    for (nm in names(fit)) estimate[i,paste(nm,spec$targets,sep="_")] <- fit[[nm]]
  }
  stopifnot(!anyNA(estimate))
  total <- total+length(estimate)
  tests[[paste0(label,"_predict")]] <- compare_tables(as.data.frame(estimate),y,paste(label,"forecast"),
                                                       NULL,names(y),1e-9)
}
cat(total,"held forecasts compared\n")
key <- c("cohort","setting","comparison","outcome")
a <- saved("disjoint_predictions.tsv")
b <- read_tsv(file.path(old,"disjoint_predictions.tsv"))
tests$effect <- compare_tables(a,b,"test scores",key,c("before","after","delta","genome_lo","genome_hi"),5e-10)
decisions <- function(d) data.frame(d[key],positive=sign(d$delta),lower=d$genome_lo>0,upper=d$genome_hi<0)
tests$decisions <- compare_tables(decisions(a),decisions(b),"decision",key)
a <- saved("disjoint_blocks.tsv.gz")
b <- read_tsv(file.path(old,"disjoint_blocks.tsv.gz"))
key <- c(key,"chrom")
tests$loss <- compare_tables(a,b,"chromosome losses",key,c("without_sse","with_sse","sst"),2e-9,1e-11)
wins <- function(d) data.frame(d[key],improved=d$with_sse<d$without_sse)
tests$wins <- compare_tables(wins(a),wins(b),"improved",key)
save_comparison(do.call(rbind,tests),"verification/external/85r05.tsv")
