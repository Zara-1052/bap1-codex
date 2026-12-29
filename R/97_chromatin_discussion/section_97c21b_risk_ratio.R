# 97_chromatin_discussion/section_97c21b_risk_ratio.R
# How much of the excess of supported RNA decreases remains after balancing measured context?
# Unit    A gene with one active intragenic summit, counted once in either group.
# Inputs  97c21 confirmed changes, 29re07 covariates, 29re09 overlap estimator and chromosome resampling.
# Outputs 97_chromatin_discussion/tables/three_* with risk ratios, plot values, weights and actual draws.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c21b_risk_ratio.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

source("29_polycomb/chromosome_draws.R")
source("29_polycomb/overlap_weights.R")
genes <- read.delim(file.path(out,"three_genes.tsv"))
features <- read.delim("29_residue/tables/gene_annotations_initial.tsv")
adjust <- c("gene_control","ln_length","pos","hidden","gc","atac_c","ac_c","ac_d","ub_c","ub_d")
display_order <- c(7,6,5,3,4,2,1,0)
seed <- 878839L
n_draws <- 3000L

# 1. Each of eight combinations has its own denominator. An open
# circle means a threshold was not met in both measurements. The
# comparison for the top row pools all seven other rows.
draws <- chromosome_draws(genes$chrom,seed=seed,draws=n_draws)
saveRDS(draws,file.path(out,"three_draws.rds"))
frequency <- function(code_id) {
  take <- genes$code==code_id
  down <- take & genes$down
  totals <- chromosome_totals(cbind(down=as.integer(down),all=as.integer(take)),genes$chrom,draws)
  stopifnot(all(totals[,"all"]>0))
  bounds <- quantile(totals[,"down"]/totals[,"all"],c(.025,.975),names=FALSE)
  data.frame(code=code_id,n=sum(take),down=sum(down),rate=sum(down)/sum(take),
      chr_low=bounds[1],chr_high=bounds[2],
      K27me1=all(genes$me1[take]),K36me3=all(genes$tri[take]),K36me2=all(genes$di[take]))
}
plot_data <- bind_rows(lapply(display_order,frequency))
print(plot_data)
write_precise(plot_data,file.path(out,"three_plot.tsv"))

# 2. Recover the risk ratio from the top row, then fit overlap
# weights. Every RNA decrease is taken from the full adjusted RNA
# analysis. Three control libraries used for baseline matching
# therefore also contribute to the RNA event calls.
high <- genes$confirmed
crude <- mean(genes$down[high])/mean(genes$down[!high])
cat("Observed ratio",crude,"\n")
key <- c("id10","landmark")
covariates <- left_join(genes[key],select(features,all_of(c(key,adjust))),
                        by=key,relationship="one-to-one")
design <- as.matrix(covariates[adjust])
# Use predicted probability of belonging to the other group,
# renormalized to unit mass separately for each group.
model <- overlap_weights(high,design)
print(model$balance)
direct <- cbind(higher=high/sum(high),comparison=(!high)/sum(!high))
matched <- cbind(higher=model$high,comparison=model$low)
stopifnot(min(1/colSums(matched^2))>=15,max(matched)<=.15,
          min(n_distinct(genes$chrom[high]),n_distinct(genes$chrom[!high]))>=6)
write_precise(model$balance,file.path(out,"three_balance.tsv"))
write_precise(data.frame(genes[key],direct_higher=direct[,1],direct_comparison=direct[,2],
   matched_higher=matched[,1],matched_comparison=matched[,2]),file.path(out,"three_weights.tsv"))

# 3. Resample chromosomes as units, preserving covariation between
# both groups. Every draw gets its own denominator while the fitted
# gene weights remain fixed. The interval represents genome sampling.
risk <- function(w,method) {
  event <- w*genes$down
  observed <- colSums(event)/colSums(w)
  sampled <- chromosome_totals(event,genes$chrom,draws)/chromosome_totals(w,genes$chrom,draws)
  positive <- sampled[,1]>0 & sampled[,2]>0
  bounds <- c(NA_real_,NA_real_)
  if (mean(positive)>=.975) {
    ratio <- sampled[positive,1]/sampled[positive,2]
    bounds <- quantile(ratio,c(.025,.975),names=FALSE)
  }
  data.frame(method,high_all=sum(w[,1]>0),low_all=sum(w[,2]>0),
      high_events=sum(event[,1]>0),low_events=sum(event[,2]>0),
      high_fraction=observed[1],low_fraction=observed[2],
      high_ess=1/sum(w[,1]^2),low_ess=1/sum(w[,2]^2),ratio=observed[1]/observed[2],
      ratio_low=bounds[1],ratio_high=bounds[2],positive_draws=sum(positive),
      draws=nrow(sampled),row.names=NULL)
}
results <- bind_rows(risk(direct,"direct"),risk(matched,"matched"))
print(results)
write_precise(results,file.path(out,"three_risks.tsv"))
cat("Saved the eight plotted rows and the adjusted RNA comparison in",out,"\n")

