# 97_chromatin_discussion/section_97c18_methylation.R
# Does baseline H3K36me2 or the H3K36me2 response identify larger DNA changes?
# Unit    A 25 kb autosomal bin, equally weighted among bins with a measured endpoint.
# Inputs  34v1 context25.rds and 34v2 chromosome bootstrap draws.
# Outputs 97_chromatin_discussion/tables/k36_{windows.tsv.gz,cells.tsv,interaction.tsv}.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c18_methylation.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

source("97_chromatin_discussion/regional_changes.R")
base <- "34_regional/tables"
context <- as.data.frame(readRDS(file.path(base,"context25.rds")))
draws <- readRDS(file.path(base,"k36_draws.rds"))
width <- 25000L
threshold <- 1
minimum_CAC <- 50L

# 1. H3K36me2 ranks average five controls and five mutants. The
# ambiguous fourth pair is absent in the primary 34t2 analysis.
# Six H2AK119ub libraries per genotype contribute to its rank change.
# Histone ranks were assigned before the DNA coverage requirement.
# The DNA sum excludes unresolved modified CpGs. EM-seq protection
# at CAC comes from two genotype-average tracks.
regions <- context %>% transmute(chrom,start,end,ncg,all_CAC_n,
    ub=adult_ub_response,control=adult_k36me2_baseline,shift=adult_k36me2_response,
    pooled=control+shift/2,adult_total_response,
    all_CAC_diff=ifelse(all_CAC_n>=minimum_CAC,all_CAC_diff,NA_real_))
stopifnot(!anyDuplicated(regions[c("chrom","start")]),all(regions$end-regions$start==width),
  all(regions$ncg>=10L),all(regions$pooled==context$adult_k36me2_meanrank),
  max(abs(context$adult_mc_response+context$adult_hmc_response-regions$adult_total_response))<1e-12)
cat(nrow(regions),"bins with CG, of which",sum(is.finite(regions$all_CAC_diff)),"also have CAC\n")
print(filter(regions,!is.finite(all_CAC_diff)) %>% select(chrom,start,end,all_CAC_n))

# 2. Divide by quintile, keeping tied values on the same side of a
# boundary. Use all bins for these divisions even when CAC is missing.
# Retain unrounded responses in percentage points.
regions$u <- quantile_bins(regions$ub,5L,FALSE)
regions$k_pooled <- quantile_bins(regions$pooled,5L,FALSE)
regions$k_control <- quantile_bins(regions$control,5L,FALSE)
regions$k_shift <- quantile_bins(regions$shift,5L,FALSE)
print(with(regions,table(k_pooled,u)))
gains <- filter(regions,u==5,k_pooled %in% c(1,5))
print(gains %>% group_by(k_pooled) %>% summarise(bins=n(),
   mean_CG=mean(adult_total_response),mean_CAC=mean(all_CAC_diff,na.rm=TRUE),
   over_one=sum(all_CAC_diff>threshold,na.rm=TRUE),known=sum(is.finite(all_CAC_diff)),
   pct=100*over_one/known))
write_precise(regions,file.path(out,"k36_windows.tsv.gz"))

# 3. In high and low H3K36me2 bins separately, subtract the low
# H2AK119ub response group from the high group. Then subtract the
# two contrasts. Resample whole chromosomes for the quoted interval.
measure <- function(definition,outcome) {
  data <- regions
  data$k <- data[[paste0("k_",definition)]]
  data$arm <- region_arm(data$k,data$u,5)
  data$change <- data[[outcome]]
  cells <- data %>% group_by(k,u) %>% summarise(count=sum(is.finite(change)),
     mean=mean(change,na.rm=TRUE),n_gain_1=sum(change>threshold,na.rm=TRUE),
     n_loss_1=sum(change< -threshold,na.rm=TRUE),.groups="drop") %>%
     mutate(spec=definition,outcome=outcome,percent_gain=100*n_gain_1/count)
  estimate <- regional_interaction(data,data$change,draws)
  list(cells=cells,estimate=data.frame(spec=definition,outcome=outcome,estimate))
}
targets <- expand.grid(spec=c("pooled","control","shift"),
          outcome=c("adult_total_response","all_CAC_diff"),stringsAsFactors=FALSE)
series <- Map(measure,targets$spec,targets$outcome)
cells <- bind_rows(lapply(series,"[[","cells"))
effects <- bind_rows(lapply(series,"[[","estimate"))
print(effects[,c("spec","outcome","difference","chrom_low","chrom_high")])
write_precise(cells,file.path(out,"k36_cells.tsv"))
write_precise(effects,file.path(out,"k36_interaction.tsv"))
cat("Saved H3K36me2 definitions, quintiles and chromosome intervals in",out,"\n")
