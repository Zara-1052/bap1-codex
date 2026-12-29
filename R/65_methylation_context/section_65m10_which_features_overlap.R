# 65_methylation_context/section_65m10_which_features_overlap.R
# Do called shore and shelf intervals lie inside genes changing in the same direction?
# Unit    One autosomal feature, with all overlaps to tested gene bodies.
# Inputs  65m01 measured BEDs, 65m08 recent count changes and two call sets.
# Outputs 65_methylation_context/tables/{context_overlap,lab_overlap,overlap_multiplicity}.tsv,
#         overlap_membership.rds and gene_hits.rds.
# From research/R run   Rscript 65_methylation_context/section_65m10_which_features_overlap.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_inputs.R")
features <- readRDS(file.path(tables,"per_feature.rds"))
tested <- readRDS(file.path(tables,"tested.rds"))
ranges <- function(x) GenomicRanges::GRanges(paste0("chr",x$chrom),IRanges::IRanges(x$start+1L,x$end))
genes <- features %>% filter(context=="genes",mark=="mc")
gene_ranges <- ranges(genes)
records <- features %>% filter(mark=="mc")

# 1. Convert BED [start,end) to closed one-based ranges. Each feature
# contributes at most once to a percentage, even if it overlaps more
# than one gene. A fully contained interval is a stronger condition.
hits <- GenomicRanges::findOverlaps(ranges(records),gene_ranges,ignore.strand=TRUE)
pairs <- data.frame(feature=S4Vectors::queryHits(hits),gene=S4Vectors::subjectHits(hits))
i <- pairs$feature
j <- pairs$gene
pairs$contained <- genes$start[j]<=records$start[i] & genes$end[j]>=records$end[i]
pairs$overlap_bp <- pmin(genes$end[j],records$end[i])-pmax(genes$start[j],records$start[i])
stopifnot(all(pairs$overlap_bp>0L))
print(head(data.frame(records[i,1:3],gene=genes$row[j],pairs)[records$context[i]=="shores",]))
saveRDS(list(features=records[c("context","row","chrom","start","end")],genes=genes$row,pairs=pairs),
        file.path(tables,"gene_hits.rds"))

# 2. Cross-check against the reduced union of all tested genes.
# Repeat within each direction and call set for the compact analysis.
has_hit <- function(flag) tabulate(i[flag],nrow(records))>0L
any_gene <- has_hit(rep(TRUE,length(i)))
all_genes <- GenomicRanges::reduce(gene_ranges)
stopifnot(all(any_gene==(GenomicRanges::countOverlaps(ranges(records),all_genes)>0L)))
contained <- has_hit(pairs$contained)
membership <- summaries <- independent <- list()
for (chem in marks) {
  z <- features[features$mark==chem,]
  stopifnot(all(z$context==records$context & z$row==records$row & z$start==records$start & z$end==records$end))
  # Earlier BED signs and the reconstructed count signs address
  # slightly different data releases. Keep both for direct checking.
  prior <- unlist(lapply(contexts,function(ctx) {
    rows <- tested[[ctx]]
    rows[[paste0(chem,"_delta")]][rows$Chromosome %in% autosomes]
  }),use.names=FALSE)
  g <- which(z$context=="genes")
  gene_calls <- z$lab_call[g]==1L
  same_sign <- function(called,delta) {
    up <- called[g] & delta[g]>0
    down <- called[g] & delta[g]<0
    above <- GenomicRanges::reduce(gene_ranges[up])
    below <- GenomicRanges::reduce(gene_ranges[down])
    ifelse(delta>0,GenomicRanges::countOverlaps(ranges(z),above)>0L,
                   GenomicRanges::countOverlaps(ranges(z),below)>0L)
  }
  labels <- data.frame(z[c("context","mark","row")],lab=z$lab_call==1L,pool=z$pool_call==1L,
      any_gene,contained,same_lab=same_sign(z$lab_call==1L,z$delta),
      same_pool=same_sign(z$pool_call==1L,z$delta),
      same_bed=has_hit(gene_calls[j] & sign(prior[i])==sign(prior[g[j]])),
      called_gene=has_hit(gene_calls[j]))
  membership[[chem]] <- labels
  summaries[[chem]] <- labels %>% group_by(mark,context) %>%
    summarise(n=n(),overlaps_tested_gene_pct=100*mean(any_gene),
      lab_calls=sum(lab),lab_calls_in_gene_pct=100*mean(any_gene[lab]),
      lab_calls_in_samedir_called_gene_pct=100*mean(same_lab[lab]),
      pool_calls=sum(pool),pool_calls_in_samedir_called_gene_pct=100*mean(same_pool[pool]),.groups="drop")
  independent[[chem]] <- labels %>% filter(context %in% c("shores","shelves")) %>%
    group_by(mark,context) %>% summarise(tested=n(),called=sum(lab),
      tested_overlap_gene_pct=100*mean(any_gene),called_overlap_gene_pct=100*mean(any_gene[lab]),
      called_contained_gene_pct=100*mean(contained[lab]),
      called_in_samedir_called_gene_pct=100*mean(same_bed[lab]),
      callrate_in_called_gene=100*mean(lab[called_gene]),n_in_called_gene=sum(called_gene),
      callrate_in_uncalled_gene_only=100*mean(lab[any_gene & !called_gene]),
      n_in_uncalled_gene_only=sum(any_gene & !called_gene),
      callrate_outside_genes=100*mean(lab[!any_gene]),n_outside_genes=sum(!any_gene),.groups="drop")
}
print(bind_rows(independent),width=Inf)
saveRDS(bind_rows(membership),file.path(tables,"overlap_membership.rds"))
write_precise(bind_rows(summaries),file.path(tables,"context_overlap.tsv"))
write_precise(bind_rows(independent),file.path(tables,"lab_overlap.tsv"))

# 3. Exact coordinate copies and overlap between different annotations
# can both repeat evidence. Record these counts separately.
multiplicity <- bind_rows(lapply(contexts,function(ctx) {
  x <- tested[[ctx]]
  z <- data.frame(chrom=x$Chromosome,start=x$Start,end=x$End)
  unique_rows <- unique(z)
  cover <- function(d) GenomicRanges::countOverlaps(ranges(d),ranges(d))>1
  data.frame(context=ctx,rows=nrow(z),extra_copies=sum(duplicated(z)),
      overlap_any=sum(cover(z)),overlap_distinct=sum(cover(unique_rows)),
      autosomal_distinct=sum(cover(unique_rows[unique_rows$chrom %in% autosomes,])))
}))
print(multiplicity)
write_precise(multiplicity,file.path(tables,"overlap_multiplicity.tsv"))
cat("Saved interval pairs and row-level overlap choices in",tables,"\n")
