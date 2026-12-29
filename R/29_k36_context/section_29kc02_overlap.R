# 29_k36_context/section_29kc02_overlap.R
# How often is a high H3K36me2 value accompanied by high H3K27me3?
# Unit    one position in one of 24 comparisons, with whole chromosomes as uncertainty units
# Inputs  29kc01 measured levels or relative changes
# Outputs 29_k36_context/tables/ k36_overlap_coordinates.tsv.gz, levels.tsv, omission and cutoff tables
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc02_overlap.R

library(data.table)
setDTthreads(1L)
source("29_visibility/within_levels.R")
source("29_polycomb/event_rates.R")
out <- "29_k36_context/tables"
profiles <- readRDS(file.path(out,"level_profiles.rds"))
autosomes <- paste0("chr",1:19)
draws <- chromosome_draws(profiles$chrom,551944L,10000L)
keys <- c("population","measurement","age","n")

# 29kc02.1  Upper quarters include ties at either boundary ----
# If a site is in the top quarter for one mark, how often is
# it in the top quarter for the other? Compare with all other
# sites. Under independence the expected overlap is the
# product of the two marginal counts divided by total sites.
example <- profiles[population=="rounded" & measurement=="adj" & age=="P21"]
print(example[,table(high36=k36>=quantile(k36,.75),high27=k27>=quantile(k27,.75))])
cuts <- profiles[,.(q36=as.numeric(quantile(k36,.75)),q27=as.numeric(quantile(k27,.75))),by=keys]
profiles[cuts,on=keys,`:=`(top36=k36>=i.q36,top27=k27>=i.q27)]
stopifnot(!anyNA(profiles$top36),!anyNA(profiles$top27))

# 29kc02.2  Repeat for all heights and changes ----
# Rank the two vectors again after each chromosome omission.
# A deletion jackknife supplies the correlation interval.
# For overlap, use 10,000 resamples of 19 chromosomes.
locations <- split(profiles,by=keys)
statistics <- omissions <- list()
for (j in seq_along(locations)) {
  d <- locations[[j]]
  key <- d[1L,..keys]
  stopifnot(setequal(d$chrom,autosomes),nrow(d)==key$n)
  observed <- cor(d$k36,d$k27,method="spearman")
  omit <- vapply(autosomes,function(chr) {
    keep <- d$chrom!=chr
    cor(d$k36[keep],d$k27[keep],method="spearman")
  },numeric(1))
  omissions[[j]] <- cbind(key,chrom=autosomes,rho=unname(omit))
  bounds <- level_interval(c(observed,omit))
  overlap <- event_comparison(d$chrom,d$top36,d$top27,"top_quarter_k27",key$population,draws)
  stats <- cbind(key,overlap,rho=observed,rho_low=bounds$chr_low,rho_high=bounds$chr_high,
           top_k36=sum(d$top36),top_k27=sum(d$top27),overlap=sum(d$top36 & d$top27),
           expected=mean(d$top36)*sum(d$top27))
  stopifnot(stats$n_case==stats$top_k36,stats$events_case==stats$overlap)

  # 29kc02.3  Does a long gene receive too much weight? ----
  # Rank all blocks together, then divide each gene's vote
  # equally across its retained blocks. The mean correlation
  # across individual genes would answer a different question.
  if (key$population=="gene_interior") {
    size <- d[, .N,by=id][d,on="id",N]
    covariance <- cov.wt(cbind(rank(d$k36),rank(d$k27)),wt=1/size,cor=TRUE)
    stats[,rho_equal_gene_weight:=covariance$cor[1L,2L]]
  }
  statistics[[j]] <- stats
}
levels <- rbindlist(statistics,fill=TRUE)
print(levels[,.(population,measurement,age,n,rho,rho_low,rho_high,overlap,expected)])
write_precise(levels,file.path(out,"k36_overlap_levels.tsv"))
write_precise(profiles,file.path(out,"k36_overlap_coordinates.tsv.gz"))
write_precise(cuts,file.path(out,"upper_quarter_boundaries.tsv"))
write_precise(rbindlist(omissions),file.path(out,"omission_correlations.tsv"))
cat("Saved",nrow(levels),"comparisons in",out,"\n")
