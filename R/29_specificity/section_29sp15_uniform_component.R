# 29_specificity/section_29sp15_uniform_component.R
# Can a single H3K27me3-like component be transferred unchanged across all genomic regions?
# Unit    one held H3K36me3 library and one split of reference intervals and H3K27me3 libraries
# Inputs  29sp04 normal profiles and 29sp05 empirical scales and active groups
# Outputs 29_specificity/tables/ specificity_holdout bounds, averages and all selected window IDs
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp15_uniform_component.R

library(data.table)
setDTthreads(1L)
source("29_specificity/quiet_profiles.R")
out <- specific_root
x <- readRDS(file.path(out,"public_windows.rds"))
r <- x[region=="reference" & clean & !overlaps_ub]
d <- readRDS(file.path(out,"active_arms.rds"))[tag=="both"]
empirical <- fread(file.path(out,"specificity_empirical.tsv"))[mark=="k36me3"]
public <- fread(file.path(public_root,"matlik_pairs.tsv"))[stage=="P21",ip]
tails <- c(.05,.10,.25,.50)

# 29sp15.1  Separate calibration and test intervals ----
# The calibration uses the upper tenth of the RNA-poor panel
# by P21 H3K27me3. Test windows exclude that set entirely.
ip <- rowMeans(r[,..public])
calibration <- r$quiet & ip>=quantile(ip[r$quiet],.90)
stopifnot(sum(calibration)==148L,nrow(d)==17L)
choices <- list(reference=!calibration,quiet=!calibration & r$quiet)
print(vapply(choices,sum,0))
triples <- combn(1:6,3,simplify=FALSE)
triples <- Filter(function(v)min(v)<4L && max(v)>3L,triples)
stopifnot(length(triples)==18L)

# 29sp15.2  Select K36-low relative to K27-high on reserved windows ----
# Three K36 libraries containing both sexes select a low ratio
# and the remaining three estimate it. Use disjoint K27 halves
# to select and measure. A negative result would challenge a
# constant component at the chosen scale.
records <- selections <- list()
for (gt in c("ctrl","mut")) {
  k27 <- lab_values(r,"me3",gt)
  k36 <- lab_values(r,"k36me3",gt)
  target27 <- lab_values(d,"me3",gt)
  target36 <- lab_values(d,"k36me3",gt)
  for (half in 0:1) {
    sets <- half_indices(half*2L)
    first <- rowMeans(k27[,sets$select])
    second <- rowMeans(k27[,sets$test])
    scale <- colMeans(k36[calibration,])/mean(second[calibration])
    index <- which(empirical$gt==gt & empirical$half==1L-half)
    reference <- empirical[index]
    stopifnot(max(abs(scale-reference$upper))<1e-7)
    for (ids in triples) {
      held <- setdiff(1:6,ids)
      ratio <- rowMeans(k36[,ids])/pmax(first,.01)
      for (name in names(choices)) {
        use <- choices[[name]]
        high <- use & first>=quantile(first[use],.75)
        for (p in tails) {
          low <- high & ratio<=quantile(ratio[high],p)
          stopifnot(sum(low)>10,mean(second[low])>0)
          h <- mean(second[low])
          k <- colMeans(k36[low,])
          tag <- data.table(gt,half,panel=name,quantile=p,pick=paste(ids,collapse=","))
          selections[[length(selections)+1L]] <- cbind(tag,landmark=r$landmark[low])
          alpha <- k[held]/h
          estimate <- data.table(target=held,n=sum(low),chroms=uniqueN(r$chrom[low]),held_H=h,held_X=k[held],
             calibration=scale[held],limit=alpha,fraction=alpha/scale[held],
             case_level=colMeans(target36[,held]),allowed_at_case=alpha*mean(target27[,sets$test]))
          records[[length(records)+1L]] <- cbind(tag,estimate)
        }
      }
    }
  }
}

# 29sp15.3  Average over selections within each held target ----
# Repeated selections reuse the libraries. The range across
# them is descriptive and cannot supply an animal-level interval.
bounds <- rbindlist(records)
fields <- c("n","chroms","held_H","held_X","calibration","limit","fraction","case_level","allowed_at_case")
averages <- bounds[,lapply(.SD,mean),by=.(gt,half,panel,quantile,target),.SDcols=fields]
print(averages[,.(mean_fraction=mean(fraction),min=min(fraction),max=max(fraction)),by=.(gt,panel,quantile)])
write_precise(bounds,file.path(out,"specificity_holdout_bounds.tsv.gz"))
write_precise(averages,file.path(out,"specificity_holdout_means.tsv"))
write_precise(rbindlist(selections),file.path(out,"component_holdouts.tsv.gz"))
cat("Saved",nrow(bounds),"held-library bounds in",out,"\n")
