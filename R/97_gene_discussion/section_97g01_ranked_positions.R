# 97_gene_discussion/section_97g01_ranked_positions.R
# Which genes and intervals enter the two slopes in the opening figure?
# Slides 1 and 4, HTML 15 and 16. Unit is a measured 5 kb interval in one gene.
# Inputs are 38c DNA grid, 38f1–2 normal signals, 96gd01 gene IDs and 38a pools.
# Outputs under 97_gene_discussion/tables are positions.tsv.gz,
# gene_ranks.tsv.gz, ranking_support.tsv and gene_pools.tsv.gz.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g01_ranked_positions.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
tables <- "97_gene_discussion/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
input <- "38_gene_contacts/tables"
names_by_gene <- fread("96_gene_development/tables/genes.tsv.gz")[,.(gene,gene_id,name)]
grid <- readRDS(file.path(input,"grid.rds"))
bins <- readRDS(file.path(input,"scale_input.rds"))
second <- readRDS(file.path(input,"secondary.rds"))
samples <- fread(file.path(input,"libraries.tsv"))
key <- c("chrom","gene","start")
example_gene <- "Kirrel3"

# 1. This group was selected after a broader analysis. Use the exact
# intervals with normal reference expression and at least six positions
# per gene. Retain the original row order within a tie in acetylation.
stopifnot(identical(bins[,..key],second[,..key]),!anyDuplicated(grid,by=key),
          !anyDuplicated(bins,by=key),setequal(names_by_gene$gene,bins$gene))
index <- grid[bins,on=key,which=TRUE]
if(anyNA(index)) {
  print(bins[which(is.na(index))[1]])
  stop("No measured DNA interval")
}
scores <- bins[,.(chrom,gene,start,ac20)]
scores[,P21ratio:=log2(second$P21_IP+.01)-log2(second$P21_input+.01)]
scores[,source_row:=.I]
scores[,sites:=grid$n[index]]
print(scores[gene==names_by_gene[name==example_gene,gene]][order(-ac20)][1:4])

# 2. First rank genes by their mean over all eligible intervals. Assign
# exactly floor(N/5) to each extreme. The interior cutoffs use the
# nearest integer. Repeat with the separate P21 IP versus input profile.
rank_exposure <- function(signal) {
  measured <- scores[,.(chrom,gene,start,source_row,sites,score=get(signal))]
  summary <- measured[,.(positions=.N,mean_signal=mean(score)),keyby=gene]
  stopifnot(min(summary$positions)>=6)
  count <- nrow(summary)
  cuts <- c(count %/% 5,round(.4*count),round(.6*count),count-count %/% 5)
  summary[,gene_rank:=rank(mean_signal,ties.method="first")]
  summary[,fifth:=findInterval(gene_rank-1,cuts)+1L]
  summary[,per_tail:=positions %/% 5L]
  summary <- names_by_gene[summary,on="gene"]

  # Independently rank positions inside each gene. No outcome, peak or
  # mutant measurement helps assign either tail.
  measured[,from_top:=rank(-score,ties.method="first"),by=gene]
  measured[,from_bottom:=rank(score,ties.method="first"),by=gene]
  measured <- summary[,.(gene,fifth,per_tail)][measured,on="gene"]
  measured[,side:=fcase(from_top<=per_tail,"high",from_bottom<=per_tail,"low",default="middle")]
  stopifnot(!any(measured$from_top<=measured$per_tail & measured$from_bottom<=measured$per_tail),
            identical(measured$source_row,seq_len(nrow(bins))))
  list(genes=summary,positions=measured)
}
assignments <- list(ac20=rank_exposure("ac20"),P21ratio=rank_exposure("P21ratio"))
genes <- rbindlist(lapply(assignments,"[[","genes"),idcol="ranking")
positions <- rbindlist(lapply(assignments,"[[","positions"),idcol="ranking")
support <- genes[,.(genes=.N,bins=sum(positions),intervals_per_tail=sum(per_tail),
                    min_positions=min(positions)),keyby=.(ranking,fifth)]
print(support)
print(genes[name==example_gene])
write_precise(positions,file.path(tables,"positions.tsv.gz"))
write_precise(genes,file.path(tables,"gene_ranks.tsv.gz"))
write_precise(support,file.path(tables,"ranking_support.tsv"))

# 3. Compute three H means in each gene and DNA pool. The between-gene
# slope uses every interval. The within-gene slope compares just its high
# and low local fifths. Both give one vote to each included gene.
H <- as.matrix(grid[index,paste0("H",samples$offset),with=FALSE])
stopifnot(identical(samples$offset,0:15),all(is.finite(H)))
gene_means <- function(groups) {
  row_mean <- function(keep) {
    group <- groups$gene[keep]
    sums <- rowsum(H[keep,,drop=FALSE],group)
    stopifnot(identical(as.integer(rownames(sums)),sort(unique(groups$gene))))
    sums/tabulate(match(group,sort(unique(group))))
  }
  all <- row_mean(rep(TRUE,nrow(groups)))
  high <- row_mean(groups$side=="high")
  low <- row_mean(groups$side=="low")
  data.table(gene=rep(as.integer(rownames(all)),ncol(all)),offset=rep(samples$offset,each=nrow(all)),
             overall=c(all),high=c(high),low=c(low),local_gap=c(high-low))
}
levels <- rbindlist(lapply(assignments,function(x) gene_means(x$positions)),idcol="ranking")
levels <- genes[,.(ranking,gene,fifth)][levels,on=.(ranking,gene)]
levels <- samples[levels,on="offset"]
print(levels[ranking=="ac20" & gene==names_by_gene[name==example_gene,gene],
             .(sample_id,overall,high,low,local_gap)])
write_precise(levels,file.path(tables,"gene_pools.tsv.gz"))
cat(nrow(levels),"gene, ranking and library combinations saved under",tables,"\n")
