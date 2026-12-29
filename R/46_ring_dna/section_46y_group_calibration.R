# 46_ring_dna/section_46y_group_calibration.R
# Can held-out predictions explain the activity gap at RING1B gains?
# Unit: one activity group after predicting individual summits, in two DNA halves.
# Inputs: 46w chromosome-held-out residuals and 46k peak classifications.
# Outputs: 46_ring_dna/tables/calibration{,_splits,_omissions}.tsv
# Working directory: research/R
# Rscript 46_ring_dna/section_46y_group_calibration.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("45_acquisition/genomic_intervals.R")
tables <- "46_ring_dna/tables"
residuals <- readRDS(file.path(tables,"tree_residual.rds"))
sites <- readRDS(file.path(tables,"properties.rds"))
predictions <- filter(residuals,source=="all")
items <- c("both_active","both_other","ub_active","ub_other","gap_gain","gap_below","extra","all_ring")
data.table::setDTthreads(1L)

# 1. The first four rows are the means of disjoint populations. Give
# every summit equal weight in the all-ring comparison, so that a small
# activity group cannot have half the weight of a much larger one.
group_means <- function(total) {
  stopifnot(all(total[,1]>0))
  a <- total[,-1,drop=FALSE]/total[,1]
  gain <- colSums(total[1:2, ])
  reference <- colSums(total[3:4, ])
  means <- rbind(a,a[1, ]-a[2, ],a[3, ]-a[4, ],a[1, ]-a[2, ]-a[3, ]+a[4, ],
         gain[-1]/gain[1]-reference[-1]/reference[1])
  rownames(means) <- items
  means
}

# 2. Link activity and significance only after prediction. The outcome
# must be recovered by adding the residual back to its held-out forecast.
groups <- split(predictions,paste(predictions$panel,predictions$stage,predictions$evaluate))
estimates <- omit <- list()
for (x in groups) {
  p <- if (x$panel[1]=="H2A") "ub" else "ring"
  context <- sites[sites$panel==p, ]
  z <- context[match(x$row,context$row), ]
  observed <- x$total+x$predicted_T
  actual <- z[[paste0("core_adult_total_B",x$evaluate[1],"_d")]]
  stopifnot(all(x$center==z$center),all(x$chrom==z$chrom),max(abs(observed-actual))<2e-6)
  use <- z$ub_direction=="gain" & z$ring_direction %in% c("gain","other")
  code <- 1L+2L*(z$ring_direction!="gain")+as.integer(!z$ctrl_ac)
  data <- cbind(n=1,observed,expected=x$predicted_T,residual=x$total,residual_m=x$mc,residual_h=x$hmc)
  total <- matrix(0,19L*4L,ncol(data),dimnames=list(NULL,colnames(data)))
  at <- match(x$chrom,autosomes)+19L*(code-1L)
  values <- rowsum(data[use, ],at[use])
  total[as.integer(rownames(values)), ] <- values
  overall <- rowsum(total,rep(1:4,each=19))
  full <- group_means(overall)
  stopifnot(max(abs(full[,"observed"]-full[,"expected"]-full[,"residual"]))<1e-6)
  sizes <- setNames(as.list(overall[,1]),paste0("n",1:4))
  tag <- x[1,c("panel","stage","evaluate")]
  estimates[[length(estimates)+1L]] <- data.frame(tag,item=items,full,sizes,row.names=NULL)
  for (i in 1:19) {
    change <- group_means(overall-total[i+19L*(0:3), ])
    omit[[length(omit)+1L]] <- data.frame(tag,item=items,chrom=autosomes[i],change[,1:3],row.names=NULL)
  }
}
splits <- bind_rows(estimates)
omissions <- bind_rows(omit)
write_precise(splits,file.path(tables,"calibration_splits.tsv"))
write_precise(omissions,file.path(tables,"calibration_omissions.tsv"))

# 3. Average the two test halves within each omission. The interval
# conditions on the same predicted values and fitted models.
summary <- list()
for (z in split(splits,paste(splits$panel,splits$stage,splits$item))) {
  stopifnot(nrow(z)==2L,all(z[1,paste0("n",1:4)]==z[2,paste0("n",1:4)]))
  select <- with(omissions,panel==z$panel[1] & stage==z$stage[1] & item==z$item[1])
  o <- omissions[select, ]
  row <- z[1,c("panel","stage","item",paste0("n",1:4))]
  for (field in c("observed","expected","residual")) {
    by_chr <- tapply(o[[field]],o$chrom,mean)[autosomes]
    half <- qt(.975,18)*sqrt(18/19*sum((by_chr-mean(by_chr))^2))
    row[[field]] <- mean(z[[field]])
    row[[paste0(field,"_lo")]] <- row[[field]]-half
    row[[paste0(field,"_hi")]] <- row[[field]]+half
  }
  summary[[length(summary)+1L]] <- row
}
calibration <- bind_rows(summary)
print(filter(calibration,item %in% c("extra","gap_gain","all_ring")) %>%
       dplyr::select(panel,stage,item,observed,expected,residual,residual_lo,residual_hi))
write_precise(calibration,file.path(tables,"calibration.tsv"))
cat("Saved split, omission and paired group predictions in",tables,"\n")
