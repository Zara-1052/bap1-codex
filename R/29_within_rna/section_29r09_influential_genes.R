# 29_within_rna/section_29r09_influential_genes.R
# Does a pooled RNA contrast reflect redistribution within genes or a change in which genes contribute?
# Unit    A gene, library and orientation in the 10 kb paired-position comparison.
# Inputs  29r03 RNA, 29r04 weights, 29c23–24 abundance decomposition and influence functions.
# Outputs 29_within_rna/tables/within_rna_{influence,influence_genes,decomposition}
#         and the 49 crossed sample differences for each policy.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r09_influential_genes.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
source("29_coding/amount_components.R")
out <- "29_within_rna/tables"
d <- readRDS("29_coding/tables/profiles_initial_map30.rds")$blocks
rna <- rna_input(d,out)
baseline <- fread(file.path(out,"within_rna_weights.tsv.gz"))[minimum_bp==10000L]
omissions <- c(0L,2L,5L,20L,50L,100L)

# 29r09.1  Compute each gene's effect on the pooled log ratio ----
# When a high-count gene changes its total contribution, the pooled
# ratio can change even if the within-gene RNA distribution is stable.
# For each gene rank the absolute change after omitting only that gene.
# Resolve ties by first appearance in the paired block table.
summarize_influence <- function(arms,genes) {
  x <- gene_components(arms)
  pooled <- ordered_change(matrix(x$total,nrow=1L))
  shift <- ordered_change(x$deleted)-pooled
  rank <- as.integer(rank(-abs(shift),ties.method="first"))
  point <- genes[,.(id,name,chrom,mass)]
  point[,shift:=shift]
  point[,rank:=rank]
  point[,contribution:=ordered_change(x$signed)]
  point[,density:=rowMeans(arms[,1L,]+arms[,2L,])/mass]
  stopifnot(abs(sum(point$contribution)-pooled)<1e-9)
  dropped <- rbindlist(lapply(omissions,function(n_drop) {
    use <- rank>n_drop
    totals <- apply(arms[use,,,drop=FALSE],c(2L,3L),sum)
    ratio <- log2(totals[1L,]/totals[2L,])
    data.table(drop=n_drop,n=sum(use),ratio=ordered_change(matrix(ratio,nrow=1L)),
               fraction_mass=sum(genes$mass[use]))
  }))
  list(genes=point,omitted=dropped)
}
w <- restore_positions(d,baseline[driver=="k36"])
group <- gene_terms(d,w)
kilobases <- pmax(1L,rna$blocks$intron_bp)/1000
sense <- gene_arms(rna$measurements$sense/kilobases,w,group$sum_by)
example <- summarize_influence(sense,group$genes)
print(example$genes[order(rank)][1:5])
print(example$omitted)

# 29r09.2  Separate within-gene redistribution from changing RNA amount ----
# Use all 7 × 7 crosses to express the difference in means. The 49
# contrasts reuse 14 libraries. Apply a chromosome jackknife and omit
# one sample at a time. Empty genes either carry the other library's
# high-side fraction or receive 1/2 by convention.
summaries <- points <- omitted <- crosses <- list()
for (assay in c("k36","me1")) {
  w <- restore_positions(d,baseline[driver==assay])
  group <- gene_terms(d,w)
  for (orientation in c("sense","opposite")) {
    stamp <- data.table(driver=assay,exclude="all",source=orientation)
    rates <- rna$measurements[[orientation]]/kilobases
    arms <- gene_arms(rates,w,group$sum_by)
    influence <- summarize_influence(arms,group$genes)
    points[[length(points)+1L]] <- cbind(influence$genes,stamp)
    omitted[[length(omitted)+1L]] <- cbind(stamp,influence$omitted)
    for (zero in c("carry","half")) {
      detail <- amount_summary(group$genes,arms,rna$samples,zero=zero,subset="all")
      identity <- cbind(stamp,empty=zero)
      rows <- amount_records(identity,detail$stats)
      stopifnot(abs(rows[metric=="total",estimate]-rows[metric=="within",estimate]-
                        rows[metric=="amount",estimate])<1e-8)
      summaries[[length(summaries)+1L]] <- rows
      crosses[[length(crosses)+1L]] <- cbind(identity,detail$samples)
    }
  }
}
effects <- rbindlist(summaries)
print(effects[empty=="carry" & source=="sense",.(driver,metric,estimate,chr_lo,chr_hi,any_zero)])
write_precise(effects,file.path(out,"within_rna_decomposition.tsv"))
write_precise(rbindlist(points),file.path(out,"within_rna_influence_genes.tsv.gz"))
write_precise(rbindlist(omitted),file.path(out,"within_rna_influence.tsv"))
write_precise(rbindlist(crosses),file.path(out,"crossed_samples.tsv.gz"))
cat("Saved gene influence and",nrow(effects),"decomposition estimates in",out,"\n")
