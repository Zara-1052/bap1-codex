# 97_gene_discussion/section_97g04_overlapping_activity.R
# Does the top gene fifth predict widening at comparable local acetylation?
# Slide 6 and HTML 17. Unit is a gene measured at both local extremes.
# Inputs from 97g01 are positions, gene levels and rank assignments.
# Outputs under 97_gene_discussion/tables are matching_cells.tsv.gz,
# matching_pools.tsv and matched_changes.tsv.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g04_overlapping_activity.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
tables <- "97_gene_discussion/tables"
ranks <- fread(file.path(tables,"gene_ranks.tsv.gz"))
positions <- fread(file.path(tables,"positions.tsv.gz"))
pools <- fread(file.path(tables,"gene_pools.tsv.gz"))
width <- .1
profiles <- c("ac20","P21ratio")
methods <- c("full","common","weighted")

# 1. Match the high and low local levels simultaneously. A pair with
# the same difference can still have very different absolute levels.
# The gene-wide ranking and the local ranking are separate choices.
tails <- positions[side!="middle",.(mean_score=mean(score)),by=.(ranking,gene,side)]
levels <- dcast(tails,ranking+gene~side,value.var="mean_score")
cells_for <- function(gene_order,local_order) {
  x <- levels[ranking==local_order,.(gene,low,high)]
  group <- ranks[ranking==gene_order,.(gene,name,top=fifth==5L)]
  x <- merge(x,group,by="gene",all=TRUE)
  stopifnot(!anyNA(x),!anyDuplicated(x$gene))
  x[,high_bin:=floor(high/width)]
  x[,low_bin:=floor(low/width)]
  x[,n_top:=sum(top),by=.(low_bin,high_bin)]
  x[,n_other:=sum(!top),by=.(low_bin,high_bin)]
  x[,mass:=pmin(n_top,n_other)]
  x[,weight:=mass/ifelse(top,n_top,n_other)]
  x[,common:=mass>0]
  # The same absolute weight enters each arm of a shared cell.
  balance <- x[,.(gap=sum(weight[top])-sum(weight[!top])),by=.(low_bin,high_bin)]
  stopifnot(max(abs(balance$gap))<1e-10)
  x[,gene_rank:=gene_order]
  x[,local:=local_order]
  x[,bin_width:=width]
  x
}
example <- cells_for("ac20","ac20")
print(example[,.(genes=.N,high=mean(high),low=mean(low),effective_weight=sum(weight)),by=.(top,common)])
print(example[common==TRUE][order(-mass)][1:6])

# 2. First restrict without weighting. Then balance the same genes by
# the smaller group size in each cell. Each result is a contrast between
# top and remaining genes within the same DNA pool.
contrast <- function(x,method) {
  local_order <- unique(x$local)
  gene_order <- unique(x$gene_rank)
  weights <- switch(method,full=rep(1,nrow(x)),common=as.numeric(x$common),weighted=x$weight)
  top <- weights*x$top
  rest <- weights*(!x$top)
  effective <- function(w) sum(w)^2/sum(w^2)
  header <- data.table(gene_rank=gene_order,local=local_order,match=method,
      top_n=sum(top>0),other_n=sum(rest>0),top_neff=effective(top),other_neff=effective(rest),
      mass=min(sum(top),sum(rest)))
  w <- data.table(gene=x$gene,top_weight=top/sum(top),other_weight=rest/sum(rest))
  v <- w[pools[ranking==local_order & stage=="adult"],on="gene"]
  stopifnot(!anyNA(v$top_weight),!anyNA(v$other_weight))
  measured <- v[,.(top_gap=sum(top_weight*local_gap),other_gap=sum(other_weight*local_gap)),
                by=.(condition,sex,batch,offset,sample_id)]
  measured[,extra:=top_gap-other_gap]
  paired <- dcast(measured,sex+batch~condition,value.var="extra")
  paired[,change:=mutant-control]
  estimate <- mean(paired$change)
  half <- qt(.975,3)*sd(paired$change)/2
  list(summary=cbind(header,adult=estimate,adult_lo=estimate-half,adult_hi=estimate+half),
       pools=cbind(header,measured))
}
print(contrast(example,"weighted")$pools[,.(sample_id,top_gap,other_gap,extra)])

# 3. Repeat both definitions of gene and position. In the original
# P21 comparison the top genes can change while P20 still assigns the
# local tails. Changing both rankings answers a different question.
members <- results <- list()
for(gene_order in profiles) for(local_order in profiles) {
  design <- cells_for(gene_order,local_order)
  members[[length(members)+1]] <- design
  for(method in methods) results[[length(results)+1]] <- contrast(design,method)
}
effects <- rbindlist(lapply(results,"[[","summary"))
print(effects[,.(gene_rank,local,match,top_n,other_n,adult,adult_lo,adult_hi)])
write_precise(rbindlist(members),file.path(tables,"matching_cells.tsv.gz"))
write_precise(rbindlist(lapply(results,"[[","pools")),file.path(tables,"matching_pools.tsv"))
write_precise(effects,file.path(tables,"matched_changes.tsv"))
cat("Saved the matched populations, weights and pool effects in",tables,"\n")
