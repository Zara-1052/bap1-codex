# 97_contact_discussion/section_97d13_midpoint_pairs.R
# How were the opposing developmental regions in the early talk matched?
# Earlier HTML talk and summary. Unit is a pair of 1 Mb windows and one library.
# Inputs are the 36e1 common-site counts and 36g1 regional features.
# Outputs in 97_contact_discussion/tables/early include candidates.tsv,
# alternatives.tsv.gz, balance.tsv, pairs.tsv, measurements.tsv.gz and samples.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d13_midpoint_pairs.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/matching.R")
setDTthreads(1L)
tables <- "97_contact_discussion/tables/early"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
source_tables <- "36_architecture/tables"
features <- readRDS(file.path(source_tables,"regional_features.rds"))
counts <- fread(file.path(source_tables,"site_counts.tsv"))
minimum_sites <- 100L
max_sd <- .5
display <- c("pc","u10_near","hmc","mc")
assays <- c(display,"transAB","raw_color","u10_trans","trans_near","share","fraction","total")

# 1. Define gain and loss using the external normal granule reference.
# This exploratory match followed inspection of the continuous relationship.
# Retain the original mm10 window identifier idx in addition to row numbers.
regions <- copy(features$regions)
stopifnot(identical(regions$idx,counts$idx),!anyDuplicated(regions$idx))
regions[,n_common:=counts$n_common]
regions[,eligible:=n_common>=minimum_sites]
print(regions[, .N,by=eligible])
kept <- which(regions$eligible)
d <- regions[kept]
change <- d$raw_B56-d$raw_B14
residual <- standardize_mb(adjust_profile(change,profile_covariates(d)$base))
cuts <- quantile(residual,c(.25,.75),names=FALSE)
gain <- change>0 & residual>=cuts[2]
loss <- change<0 & residual<=cuts[1]
cat(sum(gain),"candidate gains and",sum(loss),"candidate losses\n")

# 2. Match within chromosome. Each pair must differ by at most half a
# population SD on log central CpG density, the local mean and the
# midpoint of P14 and P56 partner CpG density. The sum used in 36h1
# and the midpoint give identical standardized distances.
matched <- match_changes(d,"mid",caliper=max_sd)
candidates <- copy(matched$candidates)
stopifnot(identical(candidates$gain,gain),identical(candidates$lose,loss))
candidates[,midpoint:=(d$raw_B14+d$raw_B56)/2]
candidates[,n_common:=d$n_common]
alternatives <- matched$alternatives
pairs <- copy(matched$pairs)
pairs[,pair:=.I]
stopifnot(all(pairs$chrom==d$chrom[pairs$gain]),all(pairs$chrom==d$chrom[pairs$loss]),
          all(d$idx[pairs$gain]==pairs$gain_idx),all(d$idx[pairs$loss]==pairs$loss_idx))
# The linear assignment maximizes the number of feasible pairs before
# minimizing their summed Euclidean distance. A feasible pair may be unused.
print(alternatives[, .N,by=.(eligible,selected)])
print(head(alternatives[gain_idx==pairs$gain_idx[1]][order(-selected,distance)]))
print(candidates[idx %in% c(pairs$gain_idx[1],pairs$loss_idx[1])])
write_precise(candidates,file.path(tables,"candidates.tsv"))
write_precise(alternatives,file.path(tables,"alternatives.tsv.gz"))
write_precise(matched$balance,file.path(tables,"balance.tsv"))
write_precise(pairs,file.path(tables,"pairs.tsv"))

# 3. The same genomic pairs enter both assays. Their two windows need
# never contact one another. At each window PC1 summarizes 25 kb bins,
# while the range measurement is log2(cis contacts ≥10 Mb / 1–9 Mb).
# DNA values average CpG percentages from different tissue pools.
pair_measurement <- function(assay) {
  groups <- all_groups(features,assay)
  observations <- do.call(cbind,groups)[kept,,drop=FALSE]
  stage <- if (assay %in% names(features$lab)) "P13" else "P12"
  annotation <- data.table(assay,track=colnames(observations),
        column=seq_len(ncol(observations))-1L,
        age=rep(c(stage,stage,"adult","adult"),times=vapply(groups,ncol,0L)),
        genotype=rep(c("control","mutant","control","mutant"),times=vapply(groups,ncol,0L)))
  gain <- observations[pairs$gain,,drop=FALSE]
  loss <- observations[pairs$loss,,drop=FALSE]
  invalid <- which(!is.finite(gain+loss),arr.ind=TRUE)
  if(nrow(invalid)) {
    print(pairs[invalid[1,1]])
    stop("Incomplete pair for ",annotation$track[invalid[1,2]])
  }
  info <- annotation[rep(seq_len(nrow(annotation)),each=nrow(pairs))]
  cbind(info,data.table(pair=rep(pairs$pair,ncol(gain)),gain=c(gain),loss=c(loss)))
}
measurements <- rbindlist(lapply(assays,pair_measurement))
measurements[,separation:=gain-loss]
print(measurements[assay=="hmc" & column==0L][1:4])
write_precise(measurements,file.path(tables,"measurements.tsv.gz"))

# 4. Give each pair one vote in a library. The resulting library
# separation is the unit used to estimate the uncertainty of a ratio.
samples <- measurements[,.(pairs=.N,gain=mean(gain),loss=mean(loss),
                            diff=mean(gain)-mean(loss),mean_diff=mean(separation)),
                         by=.(assay,column,track,age,genotype)]
stopifnot(all(samples$pairs==nrow(pairs)),max(abs(samples$diff-samples$mean_diff))<1e-9)
print(samples[assay %in% display,.(libraries=.N,separation=mean(diff)),by=.(assay,age,genotype)])
write_precise(samples,file.path(tables,"samples.tsv"))
cat(nrow(pairs),"pairs,",nrow(samples),"library readouts saved under",tables,"\n")
