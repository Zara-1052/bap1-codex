# 65_methylation_panels/section_65p07_pool_directions.R
# Are the opposite 5mCG and 5hmCG shifts consistent in four pool pairs?
# Unit    One autosomal gene interval within a sex and sequencing batch.
# Inputs  07c original adult counts, 08a sex and batch adjusted edgeR tests,
#         65m01 sample order and the 06a artifact screens.
# Outputs 65_methylation_panels/tables/ pair_directions.tsv, edge_directions.tsv
#         and pool_gene_membership.tsv.gz.
# From research/R run   Rscript 65_methylation_panels/section_65p07_pool_directions.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/pool_fractions.R")
genes <- pool_genes()
models <- edge_genes()
meta <- read_meta()
issued <- readRDS("06_reported_regions/tables/adult_genes.rds")
all_marks <- c(marks,"modc")

# 1. Verify which eight samples contribute, and which genes remain
# after the artifact masks. The descriptive pair means include all
# measured autosomal genes. The model summary uses the clean subset.
samples <- c(paste0("ctrl-",pair_ids),paste0("mut-",pair_ids))
meta <- meta[match(paste0("evoC-Bap1-",samples),meta$sample_id),]
stopifnot(!anyNA(meta),all(meta$sex[1:4]==meta$sex[5:8]),all(meta$batch[1:4]==meta$batch[5:8]),
          all(meta$condition[1:4]=="control"),all(meta$condition[5:8]=="mutant"))
print(meta)
measured <- issued[genes$source_idx+1L,]
stopifnot(!anyDuplicated(genes$source_idx),all(measured$chrom==genes$chrom),all(measured$name==genes$name),
          all(measured$start==genes$start),all(measured$end==genes$end),all(measured$autosome),
          identical(genes$analysis,measured$analysis))
members <- cbind(genes[c("source_idx","chrom","start","end","name","analysis")],measured[c("cre","artifact")])
print(with(members,table(cre,artifact,analysis)))
write_precise(members,file.path(panel_dir,"pool_gene_membership.tsv.gz"))

# 2. Inspect one female pair. Each pool contributes one fraction
# regardless of the underlying read depth. Total modified cytosine
# also includes modified calls unresolved between the two components.
pair_f <- data.frame(gene=genes$name,ctrl=within_pool(genes,"ctrl-F","mc"),
                     mut=within_pool(genes,"mut-F","mc"))
pair_f$delta_pp <- 100*(pair_f$mut-pair_f$ctrl)
print(head(pair_f))
describe_pair <- function(mark,pair) {
  x <- paired_change(genes,pair,mark)
  x <- x[is.finite(x)]
  data.frame(mark,pair,n_genes=length(x),mean_diff_pp=mean(x),
             median_diff_pp=median(x),pct_positive=100*mean(x>0))
}
by_pair <- bind_rows(lapply(all_marks,function(mark) {
  bind_rows(lapply(pair_ids,function(pair) describe_pair(mark,pair)))
}))
print(by_pair)
write_precise(by_pair,file.path(panel_dir,"pair_directions.tsv"))

# 3. For the edgeR analysis, classify a call by the fitted coefficient.
# The unthresholded summary uses the observed group difference instead.
clean <- filter(genes,analysis)
eligible <- models %>% filter(source_idx %in% clean$source_idx,mark %in% all_marks)
stopifnot(nrow(eligible)==nrow(clean)*length(all_marks))
by_model <- eligible %>% group_by(mark) %>%
  summarise(n_tested_analysis_set=n(),n_q05=sum(q<alpha),n_q05_up=sum(q<alpha & beta>0),
    n_q05_down=sum(q<alpha & beta<0),pct_up_of_calls=100*n_q05_up/n_q05,
    all_pct_delta_positive=100*mean(delta>0),all_mean_delta_pp=mean(delta),.groups="drop")
print(by_model,width=Inf)
write_precise(by_model,file.path(panel_dir,"edge_directions.tsv"))
cat("Saved paired means and the independent edgeR comparison in",panel_dir,"\n")
