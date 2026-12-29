# Rscript verification/external/check_96gd0104.R
# Match the exact published position IDs, all zero and nonzero weights,
# 128 pool means, 24 estimates and limits and the figure. Use check_96gd05.R for the displayed values.
# The original text tables used 13 significant digits. Use 38h bounds
# (1e-10 plus 1e-12 relative) for mean and t intervals, exact identities.
source("verification/core/compare.R")
source("shared/formats.R")
suppressPackageStartupMessages(library(dplyr))
out <- "96_gene_development/tables"
old <- "../investigations/gene_contacts/results"
fig <- "96_gene_development/figures"
checks <- list()
data.table::setDTthreads(2)
fetch <- function(name) read_tsv(file.path(out,name))
genes <- fetch("genes.tsv.gz")
scores <- read_parquet(file.path(old,"scale_genes.parquet")) %>%
    filter(local=="ac20", mass=="equal") %>% transmute(gene,positions=bins,score=ac20,upper=ac20_q==5)
checks$ranks <- compare_tables(genes[names(scores)],scores,"gene ranks","gene","score",1e-12)
selected <- filter(genes,upper)
t <- read_tsv("../reviews/synthesis_scale_check/top_genes.tsv")
checks$ids <- compare_tables(select(selected,gene,bins=positions,tail_bins=tail_size),
                              t[c("gene","bins","tail_bins")], "top genes","gene")
weights <- read_parquet(file.path(old,"scale_weights.parquet")) %>%
    filter(reference=="ac20", gene %in% selected$gene) %>%
    transmute(gene,chrom,start, side=case_when(within>0~"high",within<0~"low",TRUE~"middle"),
              weight_in_gene = abs(within)*nrow(scores))
bins <- fetch("positions.tsv.gz")
checks$bins <- compare_tables(bins[names(weights)],weights,"positions and weights",c("gene","chrom","start"),
                             "weight_in_gene",1e-14)
old_means <- read_tsv(file.path(old,"fifth_samples.tsv.gz")) %>%
    filter(local=="ac20",gene_rank=="ac20",fifth==5,grepl("^(high|low)_",quantity))
pools <- fetch("pool_levels.tsv")
long <- pools %>% tidyr::pivot_longer(c(M,H,T,F),names_to="mark",values_to="mean") %>%
    transmute(quantity=paste(side,mark,sep="_"),sample_id,genes,mean)
checks$pools <- compare_tables(long,old_means[names(long)],"observations",c("quantity","sample_id"),
                             "mean",1e-10,1e-12)
effects <- filter(fetch("genotype_changes.tsv"),mark!="untyped")
for (term in c("P12","adult","interaction")) {
    candidate <- effects[effects$term==term,] %>% transmute(quantity=paste(side,mark,sep="_"),
                                                        points,lo,hi,sign=sign(points),outside=lo>0|hi<0)
    ref <- unique(old_means[c("quantity",term,paste0(term,c("_lo","_hi")))])
    names(ref) <- c("quantity","points","lo","hi")
    ref$sign <- sign(ref$points)
    ref$outside <- ref$lo>0|ref$hi<0
    checks[[term]] <- compare_tables(candidate,ref,term,"quantity",c("points","lo","hi"),1e-10,1e-12)
}
chromatin <- fetch("chromatin.tsv")
terms <- read_tsv(file.path(old,"scale_fifths_terms.tsv")) %>%
    filter(gene_rank=="ac20",local=="ac20",mass=="equal",fifth==5)
ref <- unlist(terms[paste0("local_",chromatin$mark)],use.names=FALSE)
checks$signals <- compare_tables(chromatin["high_minus_low"],data.frame(high_minus_low=ref),
                                 "chromatin",numeric_fields="high_minus_low",atol=1e-10)
points <- read_tsv(file.path(fig,"individual_pools.tsv"))
checks$points <- compare_tables(points[names(points) != "x"],pools[setdiff(names(points),"x")],
                               "individual points",c("sample_id","side"))
intervals <- read_tsv(file.path(fig,"interaction_limits.tsv"))
checks$limits <- compare_tables(intervals[names(effects)],filter(effects,term=="interaction"),
                               "plotted intervals",c("side","mark"))
save_comparison(do.call(rbind,checks),"verification/external/96gd0104.tsv")
