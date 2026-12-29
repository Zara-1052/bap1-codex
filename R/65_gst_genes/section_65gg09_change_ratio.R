# 65_gst_genes/section_65gg09_change_ratio.R
# Does pooling opposite 5mCG and 5hmCG directions hide a GST association?
# Unit    One symbol with finite gene-body H2AK119ub, assigned GST and paired DNA changes.
# Inputs  65gg03 all assigned GST effects, 66t1 H2AK119ub and 66t3 DNA gene table.
# Outputs 65_gst_genes/tables/ratio_inputs.tsv.gz, ratio_population.tsv,
#         ratio_model_revisions.tsv and ratio_fits.rds.
# From research/R run
# Rscript 65_gst_genes/section_65gg09_change_ratio.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
earlier <- file.path(assay_tables,"legacy86")
marks <- read_gst("marks.tsv.gz",earlier)
ub <- read_gst("gene_ub.tsv.gz",earlier)
assigned <- query_genes("assigned_genes.tsv.gz")
minimum <- .001

# 1. Reconstruct the historical all-mark symbols. The two DNA values
# here came through a 15-significant-digit laboratory export.
# The GST outcome is the unweighted Fold across all assigned peaks.
data <- marks %>%
    transmute(gene,chr,start,end,mc_diff=as.numeric(sprintf("%.15g",mc_diff)),
              hmc_diff=as.numeric(sprintf("%.15g",hmc_diff))) %>%
    left_join(assigned %>% select(SYMBOL,mean_fold),by=c("gene"="SYMBOL"),relationship="one-to-one") %>%
    left_join(ub %>% select(symbol,gb_log2fc),by=c("gene"="symbol"),relationship="one-to-one") %>%
    mutate(available=is.finite(mean_fold) & is.finite(gb_log2fc) & is.finite(mc_diff) & is.finite(hmc_diff),
           quadrant=case_when(mc_diff>0 & hmc_diff<0 ~ "mC_up_hmC_down",
                      mc_diff<0 & hmc_diff>0 ~ "mC_down_hmC_up",
                      mc_diff>0 & hmc_diff>0 ~ "both_up",
                      mc_diff<0 & hmc_diff<0 ~ "both_down",TRUE ~ "zero"),
           ratio_ok=available & abs(hmc_diff)>minimum & mc_diff*hmc_diff<0,
           log_ratio=NA_real_)
i <- data$ratio_ok
data$log_ratio[i] <- log2(data$mc_diff[i]/-data$hmc_diff[i])
print(with(data,table(quadrant,available,ratio_ok)))
write_precise(data,file.path(gene_out,"ratio_inputs.tsv.gz"))

# 2. A positive ratio is possible in both opposed directions. The
# complete-data component model also admits like signs and exact zeros.
measured <- filter(data,available)
selected <- filter(data,ratio_ok)
sets <- list(legacy_ratio_finite=selected,
             canonical_only=filter(selected,quadrant=="mC_up_hmC_down"),
             reverse_only=filter(selected,quadrant=="mC_down_hmC_up"),
             all_finite=measured)
describe <- function(d,label) {
  d %>% group_by(quadrant) %>%
      summarise(population=label,n=n(),median_GST_fold=median(mean_fold),
                median_K119ub=median(gb_log2fc),.groups="drop")
}
population <- bind_rows(describe(measured,"all_finite"),describe(selected,"legacy_ratio_finite"))
print(population)
write_precise(population,file.path(gene_out,"ratio_population.tsv"))

# 3. Hold membership fixed within each comparison. Use centered
# residual variation after fitting an intercept. The interaction column
# is the product of the continuous log ratio and H2AK119ub change.
forms <- list(ratio=mean_fold~log_ratio,K119ub=mean_fold~gb_log2fc,
      K119ub_plus_ratio=mean_fold~gb_log2fc+log_ratio,
      K119ub_times_ratio=mean_fold~gb_log2fc*log_ratio,
      CG_component_deltas=mean_fold~mc_diff+hmc_diff,
      K119ub_plus_CG_component_deltas=mean_fold~gb_log2fc+mc_diff+hmc_diff)
inspect <- lm(forms$ratio,data=sets$canonical_only)
print(coef(inspect))
print(head(model.matrix(inspect)))
models <- summary_rows <- list()
for (label in names(sets)) {
  d <- sets[[label]]
  info <- data.frame(population=label,n=nrow(d),rho_ratio=NA_real_,
                    rho_K119ub=cor(d$mean_fold,d$gb_log2fc,method="spearman"))
  ratios <- all(is.finite(d$log_ratio))
  if (ratios) info$rho_ratio <- cor(d$mean_fold,d$log_ratio,method="spearman")
  for (name in names(forms)) {
    if (!ratios && grepl("ratio",name)) next
    fit <- lm(forms[[name]],data=d,na.action=na.fail)
    stopifnot(nobs(fit)==nrow(d))
    info[[paste0("R2_",name)]] <- 1-var(resid(fit))/var(d$mean_fold)
    models[[paste(label,name)]] <- list(gene=d$gene,design=model.matrix(fit),outcome=d$mean_fold,
                                        fitted=fitted(fit),coefficients=coef(fit))
  }
  summary_rows[[label]] <- info
}
result <- bind_rows(summary_rows)
print(result)
write_precise(result,file.path(gene_out,"ratio_model_revisions.tsv"))
saveRDS(models,file.path(gene_out,"ratio_fits.rds"))
cat("Saved",length(models),"models, with row identities and input columns in",gene_out,"\n")
