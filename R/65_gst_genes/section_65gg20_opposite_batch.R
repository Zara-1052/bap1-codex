# 65_gst_genes/section_65gg20_opposite_batch.R
# Can baseline chemistry in one batch predict continuous 5mCG changes in the other?
# Unit    A matched, clean gene interval with both batches measured.
# Inputs  65gg14 batch measurements, 65gg17 published feature reconstruction,
#         65gg19 aligned predictors, 66t1 gene-body H2AK119ub estimates.
# Outputs 65_gst_genes/tables/{section24_batch_split_continuous.tsv,
#         continuous_exclusions.tsv.gz,continuous_inputs.rds,continuous_bed.tsv}.
# From research/R run
# Rscript 65_gst_genes/section_65gg20_opposite_batch.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
batch <- query_genes("batch_measurements.rds")
features <- query_genes("predictor_populations.rds")$export24
matched <- query_genes("matched_baselines.rds")$paired_bed
ub <- read_gst("gene_ub.tsv.gz",file.path(assay_tables,"legacy86"))
required <- c("k119ub","atac_count","cpg_density","gb_log2fc",
              "ctrl_mc_b1","ctrl_mc_b2","ctrl_hmc_b1","ctrl_hmc_b2",
              "delta_mc_b1","delta_mc_b2","delta_hmc_b1","delta_hmc_b2")

# 1. The baseline audit switched from an mC call to the paired,
# continuous mC difference. Require the same coordinates for the
# response and starting fractions. Keep excluded genes for inspection.
assemble <- function(genes) {
  d <- genes %>% transmute(name=gene,chrom=chr,start,end,k119ub,atac_count,cpg_density) %>%
    left_join(batch,by=c("name","chrom","start","end"),relationship="one-to-one") %>%
    left_join(ub %>% select(symbol,gb_log2fc),by=c("name"="symbol"),relationship="one-to-one")
  d$reason <- case_when(is.na(d$analysis) ~ "no source interval",!d$analysis ~ "genomic filter",
               !complete.cases(d[required]) ~ "missing assay",TRUE ~ "included")
  print(table(d$reason))
  d
}
earlier <- assemble(features)
corrected <- assemble(matched)
excluded <- bind_rows(original=filter(earlier,reason!="included"),
      aligned=filter(corrected,reason!="included"),.id="version")
write_precise(excluded,file.path(gene_out,"continuous_exclusions.tsv.gz"))
d <- filter(earlier,reason=="included")
bed <- filter(corrected,reason=="included")

# 2. Predict the first batch's mutant minus control 5mCG change from
# the other batch's two control marks and the ATAC count. Compare the
# residual sum of squares before and after adding H2AK119ub change.
control <- lm(delta_mc_b1~ctrl_hmc_b2+ctrl_mc_b2+atac_count,data=d)
relative <- update(control,.~.+gb_log2fc)
print(c(control=summary(control)$r.squared,relative=summary(relative)$r.squared))

# 3. Repeat both directions and both same-batch comparisons. The
# H2AK119ub change was measured in parallel with the outcome and is
# descriptive. The five models have one common gene set per version.
predict_all <- function(data) {
  rows <- fits <- list()
  for (target in 1:2) for (predictor in 1:2) {
    y <- data[[paste0("delta_mc_b",target)]]
    h <- paste0("ctrl_hmc_b",predictor)
    m <- paste0("ctrl_mc_b",predictor)
    models <- list("baseline_K119ub+density+ATAC"=c("k119ub","cpg_density","atac_count"),
       "relative_K119ub_change+density+ATAC"=c("gb_log2fc","cpg_density","atac_count"),
       "baseline_hmC+ATAC"=c(h,"atac_count"),
       "baseline_CG+ATAC"=c(h,m,"atac_count"),
       "baseline_CG+ATAC+K119ub_change"=c(h,m,"atac_count","gb_log2fc"))
    for (name in names(models)) {
      x <- cbind(intercept=1,as.matrix(data[models[[name]]]))
      fit <- lm.fit(x,y)
      r2 <- 1-mean(fit$residuals^2)/mean((y-mean(y))^2)
      id <- paste(target,predictor,name)
      rows[[id]] <- data.frame(target_batch=target,predictor_batch=predictor,
           population="clean matched old feature genes with finite relative K119ub",
           model=name,n=length(y),R2=r2)
      fits[[id]] <- list(predictors=models[[name]],target=paste0("delta_mc_b",target),beta=coef(fit))
    }
  }
  list(records=data,fits=fits,summary=bind_rows(rows))
}
historical <- predict_all(d)
aligned <- predict_all(bed)
aligned$summary$population <- "matched gene loci with converted ATAC BED starts"
aligned$summary$R2_change <- aligned$summary$R2-historical$summary$R2
print(filter(historical$summary,target_batch!=predictor_batch))
print(aligned$summary %>% summarise(max_difference=max(abs(R2_change))))
saveRDS(list(historical=historical,aligned=aligned),file.path(gene_out,"continuous_inputs.rds"))
write_precise(historical$summary,file.path(gene_out,"section24_batch_split_continuous.tsv"))
write_precise(aligned$summary,file.path(gene_out,"continuous_bed.tsv"))
cat("Saved both 20-model sets in",gene_out,"\n")
