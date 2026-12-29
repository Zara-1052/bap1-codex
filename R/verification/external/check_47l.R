# Rscript verification/external/check_47l.R
# 10 digits in the switch table, compare all continuous values with
# one last printed step or 1e-11 absolute at small estimated q-values.
# Check exact loci, signs, availability and gene-selection decisions.
source("verification/core/compare.R")
source("shared/decimal_input.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression/results"
x <- tsv_decimal(file.path(tables,"switch_genes.tsv.gz"))
y <- tsv_decimal(file.path(ref,"switch_genes.tsv.gz"))
fields <- names(y)[vapply(y,is.double,TRUE)]
continuous <- setdiff(fields,c("source_idx","ncg","P12_num_contexts","adult_num_contexts","start","end"))
checks <- list(genes=compare_tables(x,y,"all_genes",numeric_fields=continuous,atol=1e-11,rtol=1e-9))
decisions <- function(g) {
  q <- grep("(_q|RNAq)$|^early_(arcsine|edgeR|unweighted)_",names(g),value=TRUE)
  call <- as.data.frame(g[q]<.05)
  signs <- sign(g[grep("^(adult|P12)_(ub|ac|atac|me3|k36me2|k36me3|ring)$",names(g))])
  data.frame(id=g$id,call,signs,adult_up=g$adult_RNA>0,early_up=g$P12_RNA>0,
             adult_quarter=abs(g$adult_RNA)>=.25,early_quarter=abs(g$P12_RNA)>=.25)
}
checks$labels <- compare_tables(decisions(x),decisions(y),"calls")
save_comparison(do.call(rbind,checks),"verification/external/47l.tsv")
