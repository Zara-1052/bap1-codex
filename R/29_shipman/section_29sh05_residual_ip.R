# 29_shipman/section_29sh05_residual_ip.R
# Does the residual H3K36 response preferentially mark high H3K27me3 or high H3K9me3 territory?
# Unit    one spatial high/low ratio per H3K36 ChIP library under fixed selection and matching
# Inputs  29sh03 CPM profiles and 29sh04 stratum assignments
# Outputs individual IP ratios, fixed-weight chromosome omissions, trimmed and raw estimates, rank correlations
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh05_residual_ip.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/profile_ratios.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
choices <- fread(file.path(out,"selectors.tsv"))
balance <- fread(file.path(out,"matched_support.tsv"))

# 29sh05.1  Compare one matched H3K36me3 profile between two tails ----
# A high-to-low ratio above one is meaningful here even if total
# recovery is very low. CPM does not establish modification abundance.
# The second CUT&RUN replicate in 29sh04 checks the group separation.
first <- readRDS(file.path(out,"matches/intergenic_QuiKO_H3K27me3_1.rds"))
rows <- first$row0+1L
data <- cell_profiles(profiles,rows,"QuiKO")
weight <- first$weights$adjusted
coverage <- data$H3K36me3[,1L]
hi <- sum(coverage*weight$high)
lo <- sum(coverage*weight$low)
print(data.table(gsm=colnames(data$H3K36me3)[1L],high=hi,low=lo,log2_ratio=log2(hi/lo)))
result <- profile_ratios(profiles$grid$chrom[rows],weight,data$H3K36me3)
print(summarize_ratios(result))

# 29sh05.2  Consider the whole distribution before focusing on tails ----
# Rank each immunoprecipitation separately against both CUT&RUN marks.
# The replicate average here belongs to the same cell-line condition.
# Keep all ties. These genomic associations do not test a causal effect.
correlations <- list()
for (area in regions) for (group in conditions) {
  rows <- window_rows(profiles$grid,area)
  assays <- cell_profiles(profiles,rows,group)
  for (target in targets) for (marker in selectors) {
    id <- paste(area,group,target,marker)
    signal <- assays[[target]]
    estimate <- cor(signal,rowMeans(assays[[marker]]),method="spearman")
    correlations[[id]] <- data.table(region=area,condition=group,library=colnames(signal),
                       target,reference=marker,n=nrow(signal),rho=as.numeric(estimate))
  }
}
rho <- rbindlist(correlations)
print(rho[region=="intergenic",.(minimum=min(rho),average=mean(rho),maximum=max(rho)),
          by=.(condition,target,reference)])
write_precise(rho,file.path(out,"shipman_correlations.tsv"))

# 29sh05.3  Use both selectors, with and without a high-signal cap ----
# Each cap is the 99.5th percentile over the eligible population for
# that library. For me3 minus me2, subtract the within-mark log ratios
# at matching replicate numbers before averaging over the three.
summary <- libraries <- omitted <- caps <- list()
for (i in seq_len(nrow(choices))) {
  scenario <- choices[i]
  id <- with(scenario,choice_id(region,condition,selector,rep))
  match_set <- readRDS(file.path(out,"matches",paste0(id,".rds")))
  rows <- match_set$row0+1L
  chromosome <- profiles$grid$chrom[rows]
  signals <- cell_profiles(profiles,rows,scenario$condition)
  raw <- signals[targets]
  for (target in targets) {
    y <- raw[[target]]
    ceiling <- apply(y,2L,linear_quantiles,p=.995)
    raw[[paste0(target,"_cap995")]] <- pmin(y,matrix(ceiling,nrow(y),ncol(y),byrow=TRUE))
    caps[[paste(id,target)]] <- data.table(id,target,gsm=colnames(y),cap=ceiling)
  }
  for (method in adjustments) {
    tag <- balance[region==scenario$region & condition==scenario$condition & selector==scenario$selector &
                    rep==scenario$rep & match==method]
    stopifnot(nrow(tag)==1L)
    w <- match_set$weights[[method]]
    measured <- lapply(raw,function(z) profile_ratios(chromosome,w,z))
    measured$me3_minus_me2 <- list(
      log2_ratio=measured$H3K36me3$log2_ratio-measured$H3K36me2$log2_ratio,
      omitted=measured$H3K36me3$omitted-measured$H3K36me2$omitted)
    for (target in names(measured)) {
      ratio <- measured[[target]]
      key <- paste(id,method,target)
      summary[[key]] <- cbind(tag,target=target,summarize_ratios(ratio))
      omitted[[key]] <- data.table(id=id,method=method,target=target,chrom=rownames(ratio$omitted),
         rep1=ratio$omitted[,1L],rep2=ratio$omitted[,2L],rep3=ratio$omitted[,3L])
      if (target %in% targets) {
        library <- data.table(target,gsm=colnames(raw[[target]]),
           upper=ratio$high,lower=ratio$low,log_ratio=ratio$log2_ratio)
        libraries[[key]] <- cbind(tag,library)
      }
    }
  }
  cat(id,"four region comparisons calculated\n")
}
effects <- rbindlist(summary)
print(effects[condition=="QuiKO" & region=="intergenic" & match=="adjusted" & target %in% targets,
      .(selector,rep,target,n_high,n_low,ratio,log_ratio,chrom_low,chrom_high)])
write_precise(effects,file.path(out,"shipman_effects.tsv.gz"))
write_precise(rbindlist(libraries),file.path(out,"shipman_ip.tsv.gz"))
write_precise(rbindlist(omitted),file.path(out,"ip_chromosome_omissions.tsv.gz"))
write_precise(rbindlist(caps),file.path(out,"ip_caps.tsv.gz"))
cat("Saved the individual CPM comparisons, cap and omission results in",out,"\n")
