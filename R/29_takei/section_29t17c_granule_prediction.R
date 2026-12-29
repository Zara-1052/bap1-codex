# 29_takei/section_29t17c_granule_prediction.R
# Does either granule label consistently improve held-chromosome prediction?
# Unit    One 200 kb region measured in both groups and both animals.
# Inputs  29t11 complete sequencing outcomes, 29t17a granule support and
#         29t09 median, mean and equal-cell summary matrices.
# Outputs 29_takei/tables/transfer/ takei_granule_prediction.tsv,
#         takei_granule_errors.tsv.gz and the chromosome draws.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t17c_granule_prediction.R

library(data.table)
setDTthreads(1L)
source("29_takei/granule_comparisons.R")
out <- transfer
bins <- fread(file.path(out,"granule_eligibility.tsv"))[shared==TRUE]
d <- supported_regions("median")[match(bins$bin_id,bin_id)]
panels <- granule_profiles(d$bin_id)
y <- as.matrix(d[,..common_targets])
variation <- target_variation(y,d$chrom)
draws <- prediction_draws(36714L)
stopifnot(identical(d$bin_id,bins$bin_id),all(draws%*%variation>0))

# 29t17c.1  Use exactly the same test regions in each prediction ----
# A different set of observed regions could mimic a better model.
# All four profiles add the same nine channels to the same baseline.
# The test errors for each chromosome share the original global mean.
effects <- errors <- list()
for (choice in names(region_fields)) {
  x <- as.matrix(d[,region_fields[[choice]],with=FALSE])
  reference <- predict_chromosomes(x,y,d$chrom)
  for (method in names(summaries)) for (name in names(panels)) {
    panel <- panels[[name]]
    signal <- profile_matrix(panel,method)
    measured <- predict_chromosomes(cbind(x,signal),y,d$chrom)
    gain <- colSums(reference-measured)/colSums(variation)
    scores <- (draws%*%(reference-measured))/(draws%*%variation)
    limits <- apply(scores,2L,quantile,c(.025,.975),names=FALSE)
    stamp <- data.table(summary=method,adjust=choice,rep=panel$rep[1L],leiden=panel$leiden[1L])
    effects[[length(effects)+1L]] <- cbind(stamp,data.table(target=common_targets,n=nrow(d),
         baseline=1-colSums(reference)/colSums(variation),delta=gain,low=limits[1L,],high=limits[2L,]))
    errors[[length(errors)+1L]] <- cbind(stamp,data.table(target=rep(common_targets,each=19L),n=nrow(d),
         chrom=rep(prediction_chromosomes,length(common_targets)),
         baseline_error=as.vector(reference),image_error=as.vector(measured),denominator=as.vector(variation)))
  }
  cat(choice,"completed in both animals\n")
}

# 29t17c.2  Compare increments across labels and animals ----
# The four estimates reuse outcomes. Treat the range as a check on
# dependence on a specific reference, with no extra biological replicates.
results <- rbindlist(effects)
print(results[summary=="median" & adjust=="context" & target %in% c("k36me2_d","me3_d")])
write_precise(results,file.path(out,"takei_granule_prediction.tsv"))
write_precise(rbindlist(errors),file.path(out,"takei_granule_errors.tsv.gz"))
write_precise(as.data.table(draws),file.path(out,"granule_prediction_draws.tsv.gz"))
cat("Saved",nrow(results),"granule prediction comparisons in",out,"\n")
