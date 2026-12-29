# 56_mixtures/pilot_amounts.R
# Unlike the preference calculation, a pilot dyad can be represented
# on only one strand. Add the observed counts before taking a ratio.
source("56_mixtures/marked_groups.R")
pilot_arms <- c("K4_RING","ac_loss","both_criteria","neither")
deletion_fields <- c("value",paste0("drop",1:19))

# The same positions and weights define averages in all 16 laboratory
# samples. A pilot estimate is added only if both mice have observations.
pilot_windows <- function(tiles,rate,flag,use_pilot) {
  value <- tiles$lab
  if (use_pilot) value <- cbind(value,control=rate[,1],mutant=rate[,2])
  row <- tiles$sites$window[flag]
  z <- rowsum(value[flag,,drop=FALSE],row,reorder=FALSE)
  indices <- as.integer(rownames(z))
  totals <- tabulate(row,nrow(tiles$windows))[indices]
  stopifnot(min(totals)>0,all(is.finite(z)),sum(totals)==sum(flag))
  list(window=indices,n=totals,mean=z/totals)
}
pilot_changes <- function(data,k) {
  z <- data$mean
  young_ctrl <- rowMeans(z[,k[1,]])
  young_mut <- rowMeans(z[,k[2,]])
  adult_ctrl <- rowMeans(z[,k[3,]])
  adult_mut <- rowMeans(z[,k[4,]])
  change <- adult_mut-adult_ctrl
  result <- cbind(normal=adult_ctrl-young_ctrl,mut_age=adult_mut-young_mut,
        difference=change-young_mut+young_ctrl,P12=young_mut-young_ctrl,adult=change,
        adult_M=z[,k[4,2]]-z[,k[3,2]],adult_F=z[,k[4,1]]-z[,k[3,1]],
        higher5=change>5,lower5=change< -5)
  if ("mutant" %in% colnames(z)) {
    pilot <- z[,"mutant"]-z[,"control"]
    result <- cbind(result,WGBS=pilot,WGBS_ctrl=z[,"control"],WGBS_mut=z[,"mutant"],
                    WGBS_more5=pilot>5,WGBS_less5=pilot< -5)
  }
  result
}
# Keep the 5-point hits as both the integer count and the fraction
# of retained windows. Each chromosome omission changes the denominator.
pilot_region_effects <- function(changes,chrom) {
  if (length(chrom)==0L) return(NULL)
  contributions <- rowsum(cbind(windows=1,changes),chrom,reorder=FALSE)
  sums <- matrix(0,19L,ncol(contributions),dimnames=list(autosomes,colnames(contributions)))
  sums[rownames(contributions),] <- contributions
  total <- jack_totals(sums)
  if (min(total[,1])==0) return(NULL)
  estimates <- t(total[,-1,drop=FALSE]/total[,1])
  colnames(estimates) <- deletion_fields
  term <- rownames(estimates)
  hits <- ifelse(endsWith(term,"5"),round(total["full",term]),NA_real_)
  data.frame(term,estimates,hits,row.names=NULL)
}
