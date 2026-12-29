# 65_methylation_context/section_65m02_recount.R
# Which intervals have measurable CpGs and do the counts recover the lab effects?
# Unit    One annotated BED interval and one adult DNA pool.
# Inputs  65m01 tested and annotated intervals, 01b/c sites and counts, X and Y quant exports.
# Outputs 65_methylation_context/tables/counts_*.rds, count_check.tsv,
#         annotated_vs_tested*, cpg_use_by_context.tsv and count_differences.tsv.gz.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m02_recount.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_counts.R")
tested <- readRDS(file.path(tables,"tested.rds"))
annotated <- readRDS(file.path(tables,"annotated.rds"))
meta <- read_meta()
ids <- meta$sample_id
minimum_depth <- 10L
queries <- bind_rows(tested)
annotation_rows <- bind_rows(lapply(contexts,function(ctx)
  data.frame(context=ctx,annotated[[ctx]][c(keys,"tested","annotation_row","duplicate")])))
stopifnot(!anyDuplicated(queries[c("context","row")]))

# 1. The threshold is an average over all eight pools, even pools with
# zero observations. Use classified depth (modified plus unmodified),
# which excludes unclassified reads in num_total.
measure_chromosome <- function(chrom) {
  if (chrom %in% autosomes) {
    chr <- paste0("chr",chrom)
    pos <- read_sites(chr)$pos
    counts <- read_counts("adult",chr)
  } else {
    data <- tabix_sites(chrom,ids)
    counts <- data$counts
    pos <- data$pos
  }
  stopifnot(identical(dimnames(counts)[[2]],ids),length(pos)==dim(counts)[1])
  depth <- counts[,,"num_modC"]+counts[,,"num_C"]
  mean_depth <- rowMeans(depth)
  use <- mean_depth>=minimum_depth

  # 2. Work in original zero-based, half-open coordinates. Retain the
  # membership of every tested row, including duplicate coordinates.
  z <- queries[queries$Chromosome==chrom,]
  selected <- site_bounds(pos[use],z$Start,z$End)
  summed <- interval_counts(counts,depth,use,selected,ids)
  result <- count_comparison(cbind(z,new_sites=selected$n,summed),meta)
  if (chrom=="1") {
    i <- which(z$context=="genes")[1]
    keep <- pos>=z$Start[i] & pos<z$End[i] & use
    print(z[i,c(keys,"name","num_contexts","mc_delta")])
    print(head(data.frame(pos0=pos[keep],depth=depth[keep,1],m=counts[keep,1,1])))
    stopifnot(sum(keep)==selected$n[i],sum(depth[keep,1])==summed[[paste0(ids[1],"|n")]][i])
  }
  # 3. Look up the same testability criterion for all annotated rows,
  # including those without an entry in either BED test result.
  a <- NULL
  if (chrom %in% autosomes) {
    a <- annotation_rows[annotation_rows$Chromosome==chrom,]
    all <- site_bounds(pos,a$Start,a$End)
    a$ref_cpgs <- all$n
    a$used_cpgs <- site_sum(use,all)
    a$mean_depth_all_cpgs <- site_mean(mean_depth,all)
  }
  cat(chrom,length(pos),"CpGs,",sum(use),"passing,",nrow(z),"tested features\n")
  list(tested=result,annotated=a)
}
chunks <- lapply(c(autosomes,"X","Y"),measure_chromosome)
recount <- bind_rows(lapply(chunks,"[[","tested"))
stopifnot(nrow(recount)==nrow(queries))
for (context in contexts) {
  d <- recount[recount$context==context,]
  d <- d[order(d$row),]
  stopifnot(identical(d$row,seq_len(nrow(d))-1L))
  saveRDS(d,file.path(tables,paste0("counts_",context,".rds")))
}

# 4. The newer count export differs slightly from the old DMR release.
# Keep the discrepancies separate from the threshold applied above.
changes <- recount %>% transmute(context,row,chrom=Chromosome,Start,End,
  old_sites=num_contexts,new_sites,old_cov=mean_coverage,new_cov,
  mc=abs(new_mc_delta-mc_delta),hmc=abs(new_hmc_delta-hmc_delta),
  different=old_sites!=new_sites,
  coverage=is.na(new_cov) | abs(new_cov-old_cov)>1e-8+1e-8*abs(old_cov))
summary <- changes %>% group_by(context,chrom) %>%
  summarise(n=n(),site_mismatch=sum(different),cov_mismatch=sum(coverage),
    mc_mismatch_1e.8=sum(mc>1e-8,na.rm=TRUE),mc_max_abs_err=max(mc,na.rm=TRUE),
    hmc_mismatch_1e.8=sum(hmc>1e-8,na.rm=TRUE),hmc_max_abs_err=max(hmc,na.rm=TRUE),.groups="drop")
names(summary) <- sub("1e.8","1e-8",names(summary),fixed=TRUE)
print(summary %>% group_by(context) %>% summarise(across(c(n,site_mismatch,cov_mismatch),sum)))
write_precise(summary,file.path(tables,"count_check.tsv"))
write_precise(filter(changes,different | coverage | mc>1e-8 | hmc>1e-8),
              file.path(tables,"count_differences.tsv.gz"))

# 5. Fraction of reference CpGs passing within annotated rows. Overlap
# can give the same CpG multiple appearances in these denominators.
covered <- bind_rows(lapply(chunks,"[[","annotated"))
by_status <- covered %>% group_by(context,tested) %>%
  summarise(n=n(),median_ref_cpgs=median(ref_cpgs),median_used_cpgs=median(used_cpgs),
            zero_used=sum(used_cpgs==0),median_depth=median(mean_depth_all_cpgs,na.rm=TRUE),.groups="drop")
use <- covered %>% group_by(context,tested) %>%
  summarise(ref=sum(ref_cpgs),used=sum(used_cpgs),n=n(),used_pct=100*used/ref,.groups="drop")
print(table(tested=covered$tested,passing=covered$used_cpgs>0))
print(use)
saveRDS(covered,file.path(tables,"annotated_vs_tested.rds"))
write_precise(by_status,file.path(tables,"annotated_vs_tested_summary.tsv"))
write_precise(use,file.path(tables,"cpg_use_by_context.tsv"))
cat("Saved",nrow(recount),"regional profiles and",nrow(covered),"annotation rows in",tables,"\n")
