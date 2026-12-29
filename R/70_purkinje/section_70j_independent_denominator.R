# 70_purkinje/section_70j_independent_denominator.R
# Do complete relative losses in the saved TKO table really mean no H was measured?
# Unit: one matched gene symbol after removal of nonfinite assay differences.
# Inputs: 70b reconstructed Purkinje gene table, 70c2 reconstructed Bap1 decimal release.
# Outputs: tables/{denominator_join.tsv.gz,diagnostic.tsv,denominator_thresholds.tsv,
#          denominator_boundaries.tsv,unjoined_symbols.tsv.gz}.
# Working directory: research/R
# Rscript 70_purkinje/section_70j_independent_denominator.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/decimal_input.R")
tables <- "70_purkinje/tables"
earlier <- "70_purkinje/historical"
floor <- .01
band <- c(.009999,.010001)
bap1 <- tsv_decimal(file.path(earlier,"binary64/demethylation_ratio_all_genes.tsv"))
tet <- tsv_decimal(file.path(earlier,"tet_ko_gene_signal.tsv"))

# 1. This arithmetic check preserves the symbol-only join. Keep
# nonmatching rows and nonfinite differences distinct, then inspect
# coordinate discrepancies separately in 70d and 70f.
b <- select(bap1,gene,delta_ratio)
shared <- inner_join(b,tet,by="gene",relationship="one-to-one")
unmatched <- bind_rows(
  anti_join(b,tet,by="gene") %>% mutate(reason="no TET symbol"),
  anti_join(tet,b,by="gene") %>% mutate(reason="no Bap1 symbol"),
  filter(shared,!is.finite(delta_ratio) | !is.finite(delta_ratio_tet)) %>% mutate(reason="nonfinite difference"))
print(count(unmatched,reason))
write_precise(unmatched,file.path(tables,"unjoined_symbols.tsv.gz"))
joined <- filter(shared,is.finite(delta_ratio),is.finite(delta_ratio_tet))
stopifnot(!anyDuplicated(joined$gene))

# 2. The second 0.01 rule acts on the WT *ratio*. The first
# acted on summed signal per gene base before the ratios were printed.
# A printed value near 0.01 cannot identify exactly which side of
# the cutoff its unrounded parent occupied.
joined <- joined %>% mutate(relative=delta_ratio_tet/pmax(ratio_wt,floor),loss=relative== -1)
stopifnot(all(joined$ratio_ko[joined$loss]==0))
checks <- nearby <- list()
for (state in c("wt","ko")) {
  h <- joined[[paste0("hmc_",state)]]
  total <- h+joined[[paste0("mc_",state)]]
  saved <- joined[[paste0("ratio_",state)]]
  close <- total>=band[1] & total<=band[2]
  stopifnot(all(saved[total<band[1]]==0))
  joined[[paste0("redivided_",state)]] <- ifelse(total>0,h/total,NA_real_)
  checks[[state]] <- data.frame(state,below=sum(total<floor),near=sum(close),
                zero_denominator=sum(total==0),zero_share_positive_H=sum(saved==0 & h>0))
  nearby[[state]] <- data.frame(state,gene=joined$gene[close],signal=total[close],
         saved=saved[close],unfloored=joined[[paste0("redivided_",state)]][close])
}
joined <- joined %>% mutate(raw_difference=redivided_ko-redivided_wt)
print(filter(joined,gene=="Lypla1"))
print(bind_rows(checks))
print(bind_rows(nearby))

# 3. Remove the density threshold on the already rounded inputs as
# a sensitivity only. The resulting median does not repair coverage.
diagnostic <- data.frame(n=nrow(joined),relative_minus_one=sum(joined$loss),
    with_positive_hm=sum(joined$loss & joined$hmc_ko>0),
    saved_median=median(joined$delta_ratio_tet),redivided_median=median(joined$raw_difference,na.rm=TRUE),
    with_denominators=sum(!is.na(joined$raw_difference)))
print(diagnostic,digits=16)
write_precise(joined,file.path(tables,"denominator_join.tsv.gz"))
write_precise(bind_rows(checks),file.path(tables,"denominator_thresholds.tsv"))
write_precise(bind_rows(nearby),file.path(tables,"denominator_boundaries.tsv"))
write_precise(diagnostic,file.path(tables,"diagnostic.tsv"))
cat("Saved the symbol-level denominator check in",tables,"\n")
