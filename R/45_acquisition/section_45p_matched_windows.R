# 45_acquisition/section_45p_matched_windows.R
# Which exact loci determine the calibrated difference?
# Unit: one positive-weight tile within a pool assignment and arm.
# Inputs: 45a DNA tiles, 45o fitted control predictions and target means.
# Outputs: 45_acquisition/tables/age_weights.rds, weight_checks.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45p_matched_windows.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/calibration.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
folder <- "45_acquisition/calibration"
pools <- read.delim(file.path(tables,"libraries.tsv"))
data.table::setDTthreads(1L)
target <- read.delim(file.path(tables,"calibrated_splits.tsv")) %>%
  filter(model=="quadratic",match=="fine",arm %in% c("gain","loss"))
tiles <- bind_rows(lapply(autosomes,primary_500))
fields <- c("pred_total","pred_hmc","pred_span")

# 1. Recover weights directly from two tables of stratum counts. The two
# arms have equal mass in every shared stratum but can have different n.
matched_weights <- function(stratum,arm) {
  levels <- max(stratum)
  gain <- tabulate(stratum[arm==1],nbins=levels)
  loss <- tabulate(stratum[arm==2],nbins=levels)
  mass <- pmin(gain,loss)
  n <- ifelse(arm==1,gain[stratum],loss[stratum])
  mass[stratum]/n/sum(mass)
}
# 2. Use the female and male evaluations separately. Keep the genomic
# coordinates, screening pair, calibration and measurement IDs together.
assignments <- diagnostics <- list()
for (e in 1:2) for (a in 1:2) {
  roles <- age_roles(e,a,pools)
  x <- tiles[abs(discovery_shift(tiles,e,a,pools))>=20, ]
  z <- age_variables(x,e,a,pools)
  arm <- ifelse(z$screen<0,2L,1L)
  for (sex in 1:2) {
    label <- c("F","M")[sex]
    assignment <- calibration_pools(x,roles,sex)
    file <- file.path(folder,paste0(e,a,"_",label,"_quadratic.rds"))
    saved <- readRDS(file)
    stopifnot(all(saved$chrom==x$chrom),all(saved$start==x$start),all(saved$arm==arm))
    estimates <- as.matrix(saved[c("total","hmc","P12_total")])
    values <- calibration_outcomes(x,z,assignment,estimates)
    stratum <- calibration_bins(values,fields,2.5)
    weights <- matched_weights(stratum,arm)
    for (k in 1:2) {
      use <- which(arm==k & weights>0)
      name <- arm_names[k]
      index <- which(target$early==e & target$late==a & target$held_sex==label & target$arm==name)
      stopifnot(length(index)==1L,abs(sum(weights[use])-1)<1e-12)
      means <- as.vector(crossprod(weights[use],as.matrix(values[use, ])))
      error <- abs(means-as.numeric(target[index,names(values)]))
      stopifnot(max(error)<1e-6)
      tag <- paste(e,a,label,name)
      diagnostics[[tag]] <- data.frame(early=e,late=a,held_sex=label,arm=name,rows=length(use),
                         mass=sum(weights[use]),max_abs=max(error),at=names(values)[which.max(error)])
      # In the exchange table both the strata and sample indices start at zero.
      assignments[[tag]] <- data.frame(x[use,c("chrom","start","wide","n")],arm=name,
          weight=weights[use],stratum=stratum[use]-1L,early=e,late=a,held_sex=label,
          cal_early=assignment$fit[1]-1L,cal_adult=assignment$fit[2]-1L,
          test_early=assignment$measured[1]-1L,test_adult=assignment$measured[3]-1L,row.names=NULL)
    }
  }
}
weights <- bind_rows(assignments)
print(bind_rows(diagnostics))
key <- weights[1,c("chrom","start")]
print(filter(weights,chrom==key$chrom,start==key$start))
saveRDS(weights,file.path(tables,"age_weights.rds"))
write_precise(bind_rows(diagnostics),file.path(tables,"weight_checks.tsv"))
cat(nrow(weights),"nonzero site weights across assignments in",tables,"\n")
