# 29_takei/section_29t20b_matched_prediction.R
# Does the granule prediction advantage survive matching cells and spot depth?
# Unit    The held-chromosome error in a fixed region set for one of twelve draws.
# Inputs  29t20a sampled counts, 29t11 sequence and laboratory profiles,
#         29t02 deposited threshold fractions, 29t16 ridge definitions.
# Outputs 29_takei/tables/transfer/ takei_depth_{per_draw,per_chrom,summary},
#         support and the chromosome resampling matrix.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t20b_matched_prediction.R

library(data.table)
setDTthreads(1L)
source("29_takei/image_prediction.R")
source("29_takei/equal_spot_depth.R")
out <- transfer
regions <- supported_regions("fraction")
counts <- readRDS(file.path(out,"equal_depth.rds"))
minimum <- 10L
draws <- prediction_draws(sampling_seed)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
stopifnot(identical(dimnames(counts)$channel,c("spots",primary_channels)))

# 29t20b.1  Compare only regions measured in every arm and draw ----
# Match the first dimension using the complete chromosome and bin ID.
# The original fractions (iteration −1) are compared on that same
# population, even when its size differs between alternative cell types.
id <- match(regions$bin_id,dimnames(counts)$bin_id)
stopifnot(!anyNA(id))
support <- lapply(competitors,function(cell) {
  smallest <- apply(counts[id,"spots",,,cell],1L,min)
  data.table(other=cell,bin_id=regions$bin_id,minimum_spots=smallest,eligible=smallest>=minimum)
})
coverage <- rbindlist(support)
print(coverage[,.N,by=.(other,eligible)])
write_precise(coverage,file.path(out,"depth_eligibility.tsv.gz"))

# 29t20b.2  Fit all held-chromosome models for one pair of populations ----
# Scores are upper-tail fractions for the same nine image channels.
# A positive advantage means the granule measurement reduces squared
# error more than the alternative at the same sites.
one_pair <- function(cell) {
  keep <- coverage[other==cell,eligible]
  d <- regions[keep]
  x <- counts[id[keep],,,,cell]
  y <- as.matrix(d[,..common_targets])
  denominator <- target_variation(y,d$chrom)
  total <- colSums(denominator)
  result <- errors <- list()
  for (label in names(region_fields)) {
    base <- as.matrix(d[,region_fields[[label]],with=FALSE])
    baseline <- predict_chromosomes(base,y,d$chrom)
    for (iteration in c(-1L,0:(n_draws-1L))) {
      predictions <- list()
      for (arm in 1:2) {
        group <- c("Granule",cell)[arm]
        if (iteration<0L) {
          markers <- as.matrix(d[,paste(group,primary_channels,sep="_"),with=FALSE])
        } else {
          z <- x[,,arm,iteration+1L]
          markers <- z[,-1L,drop=FALSE]/z[,1L]
        }
        stopifnot(all(is.finite(markers)),all(markers>=0 & markers<=1))
        predictions[[arm]] <- predict_chromosomes(cbind(base,markers),y,d$chrom)
      }
      granule <- predictions[[1L]]
      alternative <- predictions[[2L]]
      difference <- alternative-granule
      stamp <- data.table(other=cell,adjust=label,iteration=iteration,n=nrow(d))
      result[[length(result)+1L]] <- cbind(stamp,data.table(target=common_targets,
         gain=colSums(baseline-granule)/total,other_gain=colSums(baseline-alternative)/total,
         advantage=colSums(difference)/total))
      errors[[length(errors)+1L]] <- cbind(stamp,data.table(target=rep(common_targets,each=19L),
         chrom=rep(prediction_chromosomes,length(common_targets)),
         difference=as.vector(difference),denominator=as.vector(denominator)))
    }
    cat(cell,label,nrow(d),"regions in every draw\n")
  }
  list(result=rbindlist(result),errors=rbindlist(errors))
}
measurements <- parallel::mclapply(competitors,one_pair,mc.cores=workers)
bad <- which(!vapply(measurements,is.list,TRUE))
if (length(bad)) stop(competitors[bad[1L]]," ",measurements[[bad[1L]]])
per_draw <- rbindlist(lapply(measurements,"[[","result"))
per_chromosome <- rbindlist(lapply(measurements,"[[","errors"))

# 29t20b.3  Resample chromosomes of the average test error ----
# Keep draw-to-draw variation separate from the chromosome interval.
# The matched-minus-full comparison uses identical chromosome samples.
keys <- unique(per_draw[,.(other,target,adjust)])[order(other,target,adjust)]
comparisons <- list()
for (j in seq_len(nrow(keys))) {
  descriptor <- keys[j]
  per_test <- per_draw[descriptor,on=c("other","target","adjust")]
  by_chrom <- per_chromosome[descriptor,on=c("other","target","adjust")]
  original <- by_chrom[iteration<0L][match(prediction_chromosomes,chrom)]
  repeated <- by_chrom[iteration>=0L,.(difference=mean(difference),denominator=mean(denominator)),by=chrom]
  repeated <- repeated[match(prediction_chromosomes,chrom)]
  experiments <- per_test[iteration>=0L]
  stopifnot(nrow(experiments)==n_draws,max(abs(original$denominator-repeated$denominator))<1e-8)
  scale <- as.numeric(draws%*%repeated$denominator)
  sampled <- as.numeric(draws%*%repeated$difference)/scale
  unbalanced <- as.numeric(draws%*%original$difference)/scale
  observed <- sum(repeated$difference)/sum(repeated$denominator)
  stopifnot(abs(mean(experiments$advantage)-observed)<1e-9)
  full <- per_test[iteration<0L,advantage]
  interval <- quantile(sampled,c(.025,.975),names=FALSE)
  change <- quantile(sampled-unbalanced,c(.025,.975),names=FALSE)
  comparisons[[j]] <- cbind(descriptor,data.table(n=per_test$n[1L],full=full,
       balanced=observed,low=interval[1L],high=interval[2L],difference=observed-full,
       diff_low=change[1L],diff_high=change[2L],min_draw=min(experiments$advantage),
       max_draw=max(experiments$advantage),granule_gain=mean(experiments$gain),
       other_gain=mean(experiments$other_gain)))
}
summary <- rbindlist(comparisons)
print(summary[adjust=="context" & target %in% c("k36me2_d","me3_d")])
setnames(per_draw,"iteration","repeat")
setnames(per_chromosome,"iteration","repeat")
write_precise(per_draw,file.path(out,"takei_depth_per_draw.tsv"))
write_precise(per_chromosome,file.path(out,"takei_depth_per_chrom.tsv.gz"))
write_precise(summary,file.path(out,"takei_depth_summary.tsv"))
write_precise(as.data.table(draws),file.path(out,"depth_chromosome_draws.tsv.gz"))
cat("Saved",nrow(summary),"cell-type contrasts in",out,"\n")
