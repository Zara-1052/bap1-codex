# 57_alternatives/section_57x05_exposure_ratio.R
# Does the ratio of cumulative exposures change on the favored strand?
# Unit: a measured dyad eligible for the finite-coverage comparison.
# Inputs: 57a counts, 57x03 approximation, 57x04 common endpoint selections.
# Outputs: 57_alternatives/tables/hazard.tsv, hazard_screens.tsv.gz and hazard_omissions.rds.
# Working directory: research/R
# Rscript 57_alternatives/section_57x05_exposure_ratio.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/finite_depth.R")
em <- em_panel()
chrom <- match(em$panel$chrom,autosomes)
coefficients <- read.delim(file.path(review_folder,"hazard_coefficients.tsv"))
sites <- readRDS(file.path(review_folder,"finite_sites.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Use products to avoid dividing at zero modification or at complete
# saturation. Under common multiplicative exposure at each dyad, multiplying
# the two hazards in opposite orders gives equal products.
fit_exposure <- function(selection) {
  d <- selection$id$draws
  j <- match(selection$id$pair,pair_labels)
  i <- selection$rows
  score <- coefficients[coefficients$d==d,]
  y <- oriented_calls(em$methylated,i,selection$side,j,j+4L)
  n <- oriented_calls(em$depth,i,selection$side,j,j+4L)
  probability <- subsample_counts(y,n,d)
  values <- hazard_products(probability,score)
  total <- em_sums(cbind(n=1,values),chrom[i])
  if (min(total)<=0) {print(selection$id);stop("Nonpositive product on a genomic omission")}
  # Compare opposite approximation limits for the two products.
  # These bounds describe numerical approximation separately from
  # the chromosome intervals conditional on the measured libraries.
  estimate <- cbind(total[,-1]/total[,"n"],
      log2_cross=log2(total[,"positive"]/total[,"negative"]),
      log2_low=log2(total[,"pos_low"]/total[,"neg_high"]),
      log2_high=log2(total[,"pos_high"]/total[,"neg_low"]))
  list(key=selection$id,detail=data.frame(selection$id,eps=max(score$margin),selection$counts,
       t(estimate[1,]),row.names=NULL),values=estimate)
}
one <- fit_exposure(sites[[1]])
print(one$detail)
print(head(one$values))

# 2. The three degrees have different coverage. Compare the standard,
# deeper common set, shifted control and stable windows at eight draws.
runs <- parallel::mclapply(sites,fit_exposure,mc.cores=workers)
bad <- which(!vapply(runs,is.list,TRUE))
if (length(bad)) stop(runs[[bad[1]]])
keys <- bind_rows(lapply(runs,"[[","key"))
values <- lapply(runs,"[[","values")
summary <- combine_assignments(keys,values)
print(summary %>% filter(grepl("^log2",metric)) %>%
    select(group,orientation,draws,support,metric,value,chr_lo,chr_hi))
write_precise(bind_rows(lapply(runs,"[[","detail")),file.path(review_folder,"hazard_screens.tsv.gz"))
write_precise(summary,file.path(review_folder,"hazard.tsv"))
saveRDS(values,file.path(review_folder,"hazard_omissions.rds"))
cat(nrow(summary),"exposure comparisons saved in",review_folder,"\n")
