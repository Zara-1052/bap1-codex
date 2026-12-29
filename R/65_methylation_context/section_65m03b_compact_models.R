# 65_methylation_context/section_65m03b_compact_models.R
# Does reducing stored model precision change any call or any comparison with 08?
# Unit    A fitted region, mark and model within its chromosome family.
# Inputs  65m03 unrounded models and 08a historical adult gene estimates.
# Outputs 65_methylation_context/tables/{compact_models.rds,compact_boundaries.tsv,
#         crosscheck_astra_genes.tsv,full_gene_agreement.tsv}.
# From research/R run   Rscript 65_methylation_context/section_65m03b_compact_models.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_inputs.R")
full <- readRDS(file.path(tables,"pool_models.rds"))
all_tests <- read.delim("08_pool_models/historical/genes_sex_batch_models.tsv.gz")
# The mark share and the typed and untyped analyses have other denominators.
independent <- all_tests %>% filter(mark %in% c("mc","hmc","modc"))
print(table(all_tests$mark,all_tests$method))
fields <- c("delta_pp","ctrl_pct","beta","p","q","s2post","df")

# 1. The historical run wrote R text before compacting it to six
# significant digits. An intermediate decimal can put a coefficient
# exactly halfway between two output values. Keep both stages visible.
print_number <- function(x,digits) {
  use <- is.finite(x)
  x[use] <- as.numeric(sprintf(paste0("%.",digits,"g"),x[use]))
  x
}
first <- full
first[fields] <- lapply(first[fields],print_number,digits=15L)
compact <- first
compact[fields] <- lapply(compact[fields],print_number,digits=6L)
direct <- print_number(full$beta,6L)
changes <- which(direct!=compact$beta)
boundary <- data.frame(full[changes,c("context","chrom_class","row","mark","method","beta")],
              after_first=first$beta[changes],direct=direct[changes],after_both=compact$beta[changes])
print(head(boundary),digits=17)
print(table(before=full$q<.05,after=compact$q<.05))
stopifnot(all((full$q<.05)==(compact$q<.05)),
          identical(sign(full$beta),sign(compact$beta)))
write_precise(boundary,file.path(tables,"compact_boundaries.tsv"))
saveRDS(compact,file.path(tables,"compact_models.rds"))

# 2. The archive compared sorted row positions. Match on the complete
# 08a source-row, mark and method key instead. Keep both text versions.
gene_agreement <- function(values) {
  adult <- values %>% filter(context=="genes",chrom_class=="auto") %>%
    select(source_idx=row,mark,method,delta_pp,q_here=q)
  compared <- adult %>% inner_join(
    independent %>% select(source_idx,mark,method,delta,q_astra=q),
    by=c("source_idx","mark","method"),relationship="one-to-one")
  stopifnot(nrow(compared)==nrow(adult),nrow(compared)==nrow(independent))
  compared %>% group_by(mark,method) %>% summarise(
    n_here=n(),n_astra=n(),delta_max_abs_diff=max(abs(delta_pp-delta)),
    calls_here=sum(q_here<.05),calls_astra=sum(q_astra<.05),
    call_disagreements=sum((q_here<.05)!=(q_astra<.05)),.groups="drop")
}
original <- gene_agreement(first)
current <- gene_agreement(compact)
print(original)
print(current)
write_precise(original,file.path(tables,"full_gene_agreement.tsv"))
write_precise(current,file.path(tables,"crosscheck_astra_genes.tsv"))
cat("Saved full and compact gene comparisons in",tables,"\n")
