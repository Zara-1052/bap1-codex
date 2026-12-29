# 29_chromhmm/section_29ch03_library_identity.R
# Do the same H2AK119ub labels refer to the same heatmap signal?
# Unit    one segment and one animal across the January 8 and January 12 matrices
# Inputs  29ch02 state-3 row means in both matrix versions
# Outputs between-version ranks, within-version baseline and safe-to-inspect profile ratios
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch03_library_identity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
heatmaps <- file.path(out,"heatmaps")
earlier <- readRDS(file.path(heatmaps,"matrix_addison_h2ak119ub_state3_bivalent.rds"))
later <- readRDS(file.path(heatmaps,"matrix_Bullarda__h2ak119ub_state3_bivalent.rds"))
coords <- c("chrom","start","end")
stopifnot(identical(earlier$keys[,..coords],later$keys[,..coords]))

# 29ch03.1  Inspect the same control at exactly the same intervals ----
# Changing one factor for the whole library leaves every rank
# unchanged and gives a constant ratio wherever both values are
# positive. A distribution of ratios tests that explanation directly.
sample_name <- "H2AK119ubCtrl1"
profile <- copy(earlier$keys)
profile[,early:=earlier$window[,sample_name]]
profile[,late:=later$window[,sample_name]]
profile[early>0 & late>0,ratio:=early/late]
print(head(profile))
print(quantile(profile$ratio,c(.05,.25,.5,.75,.95),na.rm=TRUE))
write_precise(profile,file.path(out,"control1_profile.tsv.gz"))

# 29ch03.2  Compare every older sample with all twelve later profiles ----
# Following the original correlation, calculate the median ratio
# on positive pairs and the correlation using all rows. The two
# summation orders differ near machine precision for tied rows.
profile_pairs <- function(a,b) {
  grid <- CJ(addison=colnames(a),bullarda=colnames(b),sorted=FALSE)
  results <- lapply(seq_len(nrow(grid)),function(i) {
    x <- a[,grid$addison[i]]
    y <- b[,grid$bullarda[i]]
    positive <- x>0 & y>0
    data.table(addison=grid$addison[i],bullarda=grid$bullarda[i],
       spearman=cor(x,y,method="spearman"),median_ratio=median(x[positive]/y[positive]),
       positive=sum(positive),common_zeroes=sum(x==0 & y==0))
  })
  rbindlist(results)
}
old_new <- profile_pairs(earlier$sequential,later$sequential)
within <- profile_pairs(later$sequential,later$sequential)
extended <- profile_pairs(earlier$window,later$window)
print(within[addison!=bullarda,.(minimum=min(spearman),median=median(spearman),maximum=max(spearman))])
write_precise(old_new,file.path(out,"matrix_identity.tsv"))
write_precise(within,file.path(out,"matrix_identity_bullarda_self.tsv"))
write_precise(extended,file.path(out,"matrix_identity_extended_precision.tsv"))

# 29ch03.3  A large correlation does not identify the original library ----
# The best later profile can share cell-state structure without being
# the same animal. Retain the supplied labels and avoid reassignments.
best <- old_new[,.(best=bullarda[which.max(spearman)],maximum=max(spearman),
                  same_name=spearman[addison==bullarda]),by=addison]
best[,agrees:=addison==best]
print(best)
cat("Pairs with different best label",sum(!best$agrees),"of",nrow(best),"\n")
cat("Largest rank-correlation difference from summation order",max(abs(old_new$spearman-extended$spearman)),"\n")
write_precise(best,file.path(out,"best_heatmap_matches.tsv"))
cat("Saved the full comparison and example row profiles in",out,"\n")
