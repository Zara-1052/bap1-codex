# 65_gst_genes/section_65gg15_group_slopes.R
# Do neuronal and other genes differ in the slope of 5mCG change against 5hmCG change?
# Unit    One gene in the original gene table, or one measured autosomal interval.
# Inputs  66t3 paired marks, 65gg14 batch means, 70h neuronal assignments.
# Outputs 65_gst_genes/tables/{slope_genes.rds,stoichiometric_slopes_revision.tsv,
#         slope_omissions.tsv,slope_measurements.tsv}.
# From research/R run
# Rscript 65_gst_genes/section_65gg15_group_slopes.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/chromosome_effects.R")
marks <- read_gst("marks.tsv.gz",file.path(assay_tables,"legacy86"))
source_genes <- query_genes("batch_measurements.rds")
neuronal <- unique(read.delim("70_purkinje/tables/neuronal_mappings.tsv.gz")$symbol)

# 1. Keep the original pairing, even where the two minimum-q tests
# refer to distinct intervals. The second population uses an exact
# interval and requires measured changes in both independent batches.
legacy <- marks %>%
  transmute(chrom=chr,start,end,name=gene,is_neuronal=gene %in% neuronal,
            m=as.numeric(sprintf("%.15g",mc_diff)),h=as.numeric(sprintf("%.15g",hmc_diff)))
matched <- source_genes %>%
  filter(analysis,is.finite(delta_mc_b1),is.finite(delta_mc_b2),
         is.finite(delta_hmc_b1),is.finite(delta_hmc_b2)) %>%
  mutate(is_neuronal=name %in% neuronal,h=(delta_hmc_b1+delta_hmc_b2)/2,
         m=(delta_mc_b1+delta_mc_b2)/2)
print(table(legacy$is_neuronal))
print(table(matched$is_neuronal))
saveRDS(list(legacy=legacy,matched=matched),file.path(gene_out,"slope_genes.rds"))

# 2. An ordinary slope can inherit negatively coupled errors from
# measurements in the same pool. Compare each hydroxymethylation
# change with the other batch's methylation change. Normalize by
# between-batch covariance of the hydroxymethylation changes.
slope <- function(d) cov(d$h,d$m)/var(d$h)
cross_slope <- function(d) {
  numerator <- cov(d$delta_hmc_b1,d$delta_mc_b2)+cov(d$delta_hmc_b2,d$delta_mc_b1)
  denominator <- 2*cov(d$delta_hmc_b1,d$delta_hmc_b2)
  numerator/denominator
}
print(c(ordinary=slope(matched),cross_batch=cross_slope(matched)))
contrast <- function(d,statistic) {
  statistic(d[d$is_neuronal,])-statistic(d[!d$is_neuronal,])
}

# 3. Estimate the difference directly inside each chromosome omission.
# A confidence interval around each group's slope is not a direct test
# of their difference. Slopes near minus one do not identify an enzyme.
describe <- function(d,group,comparison,statistic) {
  genomic <- delete_autosomes(d,statistic)
  record <- data.frame(comparison,group,n=nrow(d),slope=statistic(d),
             slope_autosome=genomic$center,chr_omit_low=genomic$low,chr_omit_high=genomic$high)
  if (comparison=="legacy" && group!="neuronal_minus_nonneuronal_slope") {
    record$intercept <- mean(d$m)-record$slope*mean(d$h)
    record$mean_total <- mean(d$m+d$h)
    record$abs_total_gt1pp <- sum(abs(d$m+d$h)>.01)
  }
  list(result=record,omitted=data.frame(comparison,group,as.data.frame(t(genomic$omissions))))
}
groups <- function(d) list(all=d,neuronal=d[d$is_neuronal,],non_neuronal=d[!d$is_neuronal,])
original <- groups(legacy)
clean <- groups(matched)
old <- lapply(names(original),function(group) describe(original[[group]],group,"legacy",slope))
new <- lapply(names(clean),function(group) describe(clean[[group]],group,"cross_batch_covariance",cross_slope))
delta <- "neuronal_minus_nonneuronal_slope"
old[[4]] <- describe(legacy,delta,"legacy",function(x) contrast(x,slope))
new[[4]] <- describe(matched,delta,"cross_batch_covariance",function(x) contrast(x,cross_slope))
estimates <- c(old,new)
comparable <- bind_rows(lapply(names(clean),function(group) {
  d <- clean[[group]]
  data.frame(comparison="matched_intervals",group,n=nrow(d),slope=slope(d),
             mean_total=mean(d$h+d$m),abs_total_gt1pp=sum(abs(d$h+d$m)>.01))
}))
result <- bind_rows(lapply(estimates,"[[","result"),list(comparable))
print(result)
write_precise(result,file.path(gene_out,"stoichiometric_slopes_revision.tsv"))
write_precise(bind_rows(lapply(estimates,"[[","omitted")),file.path(gene_out,"slope_omissions.tsv"))
write_precise(comparable,file.path(gene_out,"slope_measurements.tsv"))
cat("Saved both populations, eight deletion series and the direct group contrasts in",gene_out,"\n")
