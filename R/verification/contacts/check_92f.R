# Rscript verification/contacts/check_92f.R
source("verification/contacts/compare.R")
out <- "92_provenance/tables/checks"
audit <- "../reviews/opus_audit/code_main"
read <- function(f) fread(file.path(out,f))
checks <- list()
d <- read("directions.tsv")
checks$pc <- check_columns(d,data.table(stage=c("adult","P13"),rows=95394L,missing=0L,
      dirty=6946L,max_diff=0,reverse=-1),"autosomal PC1",keys="stage",tolerance=1e-14,exact=c("rows","dirty","missing"))
examples <- read("rna_examples.tsv")
checks$genes <- check_columns(examples[,.(gene_symbol,log2FoldChange=round(log2FoldChange,6),padj=signif(padj,7))],
     data.table(gene_symbol=c("Dnmt1","Eomes","Bap1"),log2FoldChange=c(.315862,-1.453637,-.09788),
          padj=c(3.879745e-3,2.331576e-18,.8093152)),"RNA spot directions",keys="gene_symbol")
x <- read("own_peak.tsv.gz")
d <- read("own_peak_order.tsv")
checks$interval <- check_columns(data.table(genes=nrow(x),differences=sum(x$original!=x$ordered),
                  sites=sum(d$sites),overlap=sum(d$overlap),nonmonotone=sum(d$nonmonotone)),
          data.table(genes=20672,differences=0,sites=16710,overlap=0,nonmonotone=0),"RNA interval searches")
u <- read("rna_quintile_directions.tsv")
u[,frac_down_sig:=frac_significant]
b <- fread("../investigations/ub_composition/results/map_rna_quintiles.tsv")
checks$field <- check_columns(u,b,"direction label before correction",keys="map_q",tolerance=1e-12,exact="n")
checks$regions <- check_columns(read("me3_sets.tsv"),fread(file.path(audit,"results/me3_set_composition.tsv")),
                   "alternative H3K27me3 panels",keys="set",tolerance=1e-14)
# A small denominator near the positivity bound magnifies input rounding.
# 1e-10 absolute covers summation and the background subtraction.
a <- read("igg_sweep.tsv")
a[,b:=round(b,4)]
reference <- fread(file.path(audit,"verify/results/igg_sweep_bound.tsv"))
setnames(a,"b","fraction")
setnames(reference,"b","fraction")
checks$igg <- check_columns(a,reference,"IgG positivity curve",keys="fraction",tolerance=1e-10)
write_comparisons(checks,"92f.tsv")
