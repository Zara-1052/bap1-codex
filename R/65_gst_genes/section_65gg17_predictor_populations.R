# 65_gst_genes/section_65gg17_predictor_populations.R
# Which measured genes contributed to each published prediction comparison?
# Unit    One gene with an mC or hmC test, before matching the predictors.
# Inputs  06e minimum-q tests, run-5 5hmCG extracts, 66t1 body signals,
#         65gg16 ATAC assignments, 11a adult RNA table.
# Outputs 65_gst_genes/tables/{baseline_extract.tsv.gz,predictor_eligibility.tsv.gz,
#         predictor_counts.tsv,predictor_populations.rds,feature23.tsv.gz,feature24.tsv.gz}.
# From research/R run
# Rscript 65_gst_genes/section_65gg17_predictor_populations.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
extract <- read_bed(fraction_file("genes","hmc"))
ub <- read_gst("gene_ub.tsv.gz",file.path(assay_tables,"legacy86"))
atac <- query_genes("atac_baseline_counts.tsv.gz")
rna <- read.delim("11_workbooks/tables/adult_genes.tsv")
selected_annotation <- "as_written_v321"
full_model <- hyper_dmr~k119ub+atac_count+cpg_density+baseline_mc+baseline_hmc+
                         log_gene_length+log_expression

# 1. These two named columns are the male and female batch-1 controls.
# Average them before rounding, since ties in this predictor affect AUC.
# The earlier first-row rule was applied before excluding missing values.
print(names(extract))
stopifnot(identical(names(extract)[c(4,6)],paste0("evoC-Bap1-ctrl-",c("M","F"),"_num_hmc_region_frac")))
all_extract <- extract %>% transmute(gene=Name,region_chr=paste0("chr",Chromosome),
  region_start=Start,region_end=End,hmc_ctrl_M=.data[[names(extract)[4]]],
  hmc_ctrl_F=.data[[names(extract)[6]]],wt_hmc=(hmc_ctrl_M+hmc_ctrl_F)/2,
  first=!duplicated(gene),usable=first & is.finite(wt_hmc))
baseline <- filter(all_extract,usable)
write_precise(all_extract,file.path(gene_out,"baseline_extract.tsv.gz"))
signal <- ub %>% transmute(gene=symbol,gb_ctrl_signal) %>%
    filter(is.finite(gb_ctrl_signal)) %>% distinct(gene,.keep_all=TRUE)
expression <- rna %>% filter(!is.na(gene_symbol),nzchar(gene_symbol),is.finite(baseMean)) %>%
   transmute(gene=gene_symbol,log_expression=log10(baseMean+1)) %>% distinct(gene,.keep_all=TRUE)

# 2. The first question predicts any 5hmCG call. All three models in
# the comparison need a finite H2AK119ub measurement. The exported
# baseline probability was fit on the larger DNA-only population.
hmc <- calls$adult_hmc %>% select(gene,chr,start,end,dmr_qvalue,mod_difference,significant)
baseline_all <- baseline %>%
   inner_join(hmc,by="gene",relationship="one-to-one") %>%
   left_join(signal,by="gene",relationship="one-to-one") %>%
   mutate(same_interval=region_chr==chr & region_start==start & region_end==end)
model23 <- filter(baseline_all,is.finite(gb_ctrl_signal))
dna_fit <- glm(significant~wt_hmc,data=baseline_all,family=binomial())
export23 <- baseline_all %>% mutate(pred_prob_a=predict(dna_fit,newdata=baseline_all,type="response")) %>%
   arrange(desc(wt_hmc))
print(with(baseline_all,table(same_interval,has_signal=is.finite(gb_ctrl_signal))))
write_precise(export23,file.path(gene_out,"feature23.tsv.gz"))

# 3. The second question predicts positive significant 5mCG changes.
# Use the earlier reported interval width in the density denominator.
# Leave missing ATAC counts missing. A zero would silently change the
# original positive-assignment requirement.
mc <- calls$adult_mc %>%
  transmute(gene,chr,start,end,baseline_mc=mean_mod_group1,
            cpg_density=num_contexts/(end-start),log_gene_length=log10(end-start),
            hyper_dmr=significant & mod_difference>0,mod_difference,dmr_qvalue,significant)
all24 <- mc %>%
  left_join(signal %>% rename(k119ub=gb_ctrl_signal),by="gene",relationship="one-to-one") %>%
  left_join(baseline %>% select(gene,baseline_hmc=wt_hmc,region_chr,region_start,region_end),
            by="gene",relationship="one-to-one") %>%
  left_join(expression,by="gene",relationship="one-to-one") %>%
  mutate(same_interval=region_chr==chr & region_start==start & region_end==end)
groups <- split(atac,paste(atac$geometry,atac$release,sep="_"))
samples <- eligibility <- list()
for (label in names(groups)) {
  controls <- groups[[label]]
  d <- left_join(all24,controls,by="gene",relationship="one-to-one")
  included <- complete.cases(d[all.vars(full_model)])
  samples[[label]] <- d[included,]
  eligibility[[label]] <- d %>% transmute(gene,variant=label,
    ub=is.finite(k119ub),control_peaks=is.finite(atac_count),
    measured_h=is.finite(baseline_hmc),rna=is.finite(log_expression),same_interval,included)
}
eligibility <- bind_rows(eligibility)
summary <- eligibility %>% group_by(variant) %>%
   summarise(tested=n(),with_ub=sum(ub),with_atac=sum(control_peaks & ub),
      with_h=sum(measured_h & control_peaks & ub),with_rna=sum(included),
      different_h_locus=sum(included & !same_interval),.groups="drop")
print(summary)
write_precise(summary,file.path(gene_out,"predictor_counts.tsv"))
write_precise(eligibility,file.path(gene_out,"predictor_eligibility.tsv.gz"))

# 4. Preserve the pre-export order, values and keys for 65gg18. Also
# retain the original descending prediction order used by the audit.
model24 <- samples[[selected_annotation]]
stopifnot(nrow(model24)>0)
fit <- glm(full_model,data=model24,family=binomial())
export24 <- model24 %>% mutate(pred_prob_full=predict(fit,newdata=model24,type="response")) %>%
  arrange(desc(pred_prob_full))
write_precise(export24,file.path(gene_out,"feature24.tsv.gz"))
saveRDS(list(model23=model23,model24=model24,sensitivity=samples,
      export23=export23,export24=export24),file.path(gene_out,"predictor_populations.rds"))
cat("Saved",nrow(model23),"5hmCG and",nrow(model24),"5mCG records in",gene_out,"\n")
