# 65_methylation_context/section_65m19_reporting.R
# Which statements depend on the choice of denominator or on how a panel was labelled?
# Unit    One reported claim about annotation rows, a pool effect or a tested family.
# Inputs  65m01–18 count, fit and plot tables, lab's enrichment_go_bp.tsv.
# Outputs 65_methylation_context/tables/report_*.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m19_reporting.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_inputs.R")
lab_file <- file.path(dirname(modality),"plots/visualizations/tables/enrichment_go_bp.tsv")
summary <- read.delim(file.path(tables,"context_summary.tsv"))
bed <- readRDS(file.path(tables,"tested.rds"))
features <- readRDS(file.path(tables,"per_feature.rds"))
deciles <- read.delim(file.path(tables,"stratified_by_information.tsv"))
ranks <- read.delim(file.path(tables,"extract_partitions.tsv"))
near_y <- read.delim(file.path(tables,"chrY_depth.tsv"))
samples <- read_meta()

# 1. Count mismatches in measured CpGs separately from repeated
# annotations. Count overlaps as each additional row meeting an
# earlier row in start order. Report them before and after deduplication.
extra_overlap <- function(d) {
  sum(vapply(split(d,d$Chromosome),function(group) {
    sorted <- group[order(group$Start),]
    sum(sorted$Start[-1]<head(cummax(sorted$End),-1))
  },0L))
}
quality <- bind_rows(lapply(contexts,function(ctx) {
  x <- region_counts(ctx)
  unique_rows <- x[!duplicated(x[keys]),]
  count <- sum(x$new_sites!=x$num_contexts)
  data.frame(context=ctx,total=nrow(x),sites_differ=count,
      same_percent=100*(1-count/nrow(x)),all_overlap=extra_overlap(x),
      distinct_overlap=extra_overlap(unique_rows),duplicates=nrow(x)-nrow(unique_rows),
      mc_median_pp=median(abs(x$mc_delta-x$new_mc_delta))*100,
      mc_p99_pp=quantile(abs(x$mc_delta-x$new_mc_delta),.99)*100,
      hmc_median_pp=median(abs(x$hmc_delta-x$new_hmc_delta))*100,
      hmc_p99_pp=quantile(abs(x$hmc_delta-x$new_hmc_delta),.99)*100,row.names=NULL)
}))
all_rows <- bind_rows(lapply(contexts,region_counts))
pooled <- bind_rows(lapply(marks,function(mark) {
  change <- 100*(all_rows[[paste0("new_",mark,"_delta")]]-all_rows[[paste0(mark,"_delta")]])
  data.frame(mark,n=length(change),median_pp=median(abs(change)),p99_pp=quantile(abs(change),.99),
             largest_pp=max(abs(change)),row.names=NULL)
}))
print(pooled)
write_precise(pooled,file.path(tables,"report_release.tsv"))
print(quality)
cat("Site counts agree for",100*(1-sum(quality$sites_differ)/sum(quality$total)),"% of all tested rows\n")
write_precise(quality,file.path(tables,"report_coverage.tsv"))

# 2. Distinguish the two pool models in the Cre block comparison and
# in each displayed coverage stratum. Both have the same denominator.
block <- features %>% filter(mark=="mc",context %in% c("genes","shores","shelves","promoters")) %>%
  mutate(inside=chrom=="8" & end>30000000L & start<43000000L) %>%
  group_by(context,inside) %>% summarise(rows=n(),lab=100*mean(lab_call),limma=100*mean(pool_call),
       edgeR=100*mean(edgeR_call),method_difference=edgeR-limma,.groups="drop")
print(block)
write_precise(block,file.path(tables,"report_cre.tsv"))
deciles <- deciles %>% mutate(one_based=decile+1L,appears_in_C=mark=="mc" &
      context %in% contexts[1:4] & n>=100,edgeR_minus_limma=edgeR_pct-pool_pct)
write_precise(deciles,file.path(tables,"report_deciles.tsv"))

# 3. A three-versus-one genotype mixture need not outrank every
# balanced two-versus-two split. Check the ordering in every assay.
placement <- bind_rows(lapply(c("msq","msq_centered","frac_ge2","exact_ge2"),function(field) {
  ranks %>% filter(region=="autosomes") %>% group_by(context,mark) %>%
    mutate(rank=rank(-.data[[field]],ties.method="min")) %>%
    summarise(stat=field,last_half=max(rank[abs(genotype_loading)==.5]),
      first_free=min(rank[genotype_loading==0]),sex=rank[which(label=="S")],.groups="drop")
}))
print(placement %>% filter(first_free<18 | last_half>17))
write_precise(placement,file.path(tables,"report_rank.tsv"))

# 4. A batch-1 range alone misses the second batch at Kdm5d. Retain
# raw, classified and retained depths for every tested pool on Y.
pool_depths <- near_y %>% left_join(samples %>% select(sample_id,batch),by=c(sample="sample_id"),
                                     relationship="many-to-one") %>%
  mutate(mean_observed_total=total_reads/observed_sites,
         mean_passing_classified=passing_reads/passing_sites)
range_table <- pool_depths %>% filter(name %in% c("Kdm5d","Uty") | start==90741077) %>%
  group_by(context,name,start,sex,batch) %>%
  summarise(total_min=min(total_reads),total_max=max(total_reads),
     low_observed=min(mean_observed_total),high_observed=max(mean_observed_total),
     low_passing=min(mean_passing_classified),high_passing=max(mean_passing_classified),.groups="drop")
print(range_table)
write_precise(range_table,file.path(tables,"report_Y.tsv"))

# 5. Compare the available lab GO output under its recorded denominator
# with the all-chromosome reconstruction in the installed OrgDb version.
old <- read.delim(lab_file,quote="",check.names=FALSE)
current <- readRDS(file.path(tables,"go_terms.rds"))$all_chromosomes$values
joint <- full_join(old %>% select(ID,GeneRatio,BgRatio,p.adjust,qvalue),
                   current %>% select(ID,GeneRatio,BgRatio,p.adjust,qvalue),
                   by="ID",suffix=c("_lab","_current"),relationship="one-to-one") %>%
  mutate(in_lab=!is.na(p.adjust_lab) & p.adjust_lab<=.05 & qvalue_lab<=.05,
         in_current=!is.na(p.adjust_current) & p.adjust_current<=.05 & qvalue_current<=.05)
print(table(joint$in_lab,joint$in_current))
write_precise(joint,file.path(tables,"report_go.tsv"))
cat("Saved the reporting comparisons in",tables,"\n")
