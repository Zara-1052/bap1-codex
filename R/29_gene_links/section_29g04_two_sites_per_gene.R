# 29_gene_links/section_29g04_two_sites_per_gene.R
# Can two non-overlapping summits in the same gene retain different H3K36 responses?
# Unit    one oriented pair of 4,001 bp windows per eligible gene in each disjoint library split
# Inputs  29g01 single-gene overlaps and 29l0 independent replicate panels
# Outputs 29_gene_links/tables/ candidate positions, selected pairs, feature means and chromosome intervals
# From research/R in mariner_env run
# Rscript 29_gene_links/section_29g04_two_sites_per_gene.R

library(data.table)
setDTthreads(1L)
source("29_gene_links/gene_links.R")
out <- link_root
scopes <- c("training","holdout","all")
fields <- c("select","held","me3_d","me3_c","f_me3_d","ub_d","Fold","ac_d","ac_c","ub_c","atac_d","atac_c",
            "pos","k36me2_d","k36me3_d","rna_cov_change","z_d","ring_d","pc_d","sum_d","mc_d","hmc_d","e_me3_d",
            "z_c","k27me1_d")

# 29g04.1  Enumerate distinct pairs before using measured H3K36 ----
# Both complete windows must lie in the same coding gene without
# touching any other gene. Their centers must be at least 4,001 bp
# apart. A large gene may contribute many candidate pairs.
nonoverlapping <- function(x) {
  pair <- x[,{
    if (.N<2L) NULL else {
      z <- combn(.I,2L)
      list(a=z[1L,],b=z[2L,])
    }
  },by=ensembl]
  pair[,distance:=x$center[b]-x$center[a]]
  pair[distance>=4001L]
}

# 29g04.2  Choose the largest observed separation within a gene ----
# Use only the selection libraries for direction. Keep the first
# extreme in genomic order if absolute differences tie. A zero
# difference assigns the second site to the upper position.
orient <- function(x,pairs,changes,pick,check,mark,turn) {
  selected <- ordered_mean(changes[,pick])
  held_out <- ordered_mean(changes[,check])
  pairs <- copy(pairs)
  pairs[,contrast:=selected[a]-selected[b]]
  winners <- pairs[,.I[which.max(abs(contrast))],by=ensembl]$V1
  x[,select:=selected]
  x[,held:=held_out]
  q <- pairs[winners]
  high <- ifelse(q$contrast>0,q$a,q$b)
  low <- ifelse(q$contrast>0,q$b,q$a)
  stopifnot(all(x$ensembl[high]==x$ensembl[low]),all(x$select[high]>=x$select[low]))
  values <- as.matrix(x[,..fields])
  difference <- values[high,,drop=FALSE]-values[low,,drop=FALSE]
  stopifnot(all(is.finite(difference)))
  labels <- data.table(chrom=x$chrom[high],gene=q$ensembl,distance=q$distance,
                       high_id=x$landmark[high],low_id=x$landmark[low],mark=mark,turn=turn)
  cbind(as.data.table(difference),labels)
}

# 29g04.3  Compare all chosen sites to similar activity changes ----
# Each gene contributes one oriented difference. The second set
# additionally limits the absolute ub difference to 0.3 and ac to
# 0.6. The denominators therefore vary by mark and selection split.
summarize_pairs <- function(d) {
  choices <- list(all=d,similar=d[abs(ub_d)<=.3 & abs(ac_d)<=.6])
  results <- list()
  for (key in names(choices)) {
    x <- choices[[key]]
    if (nrow(x)<10L) next
    values <- as.matrix(x[,..fields])
    draws <- gene_draws(x$chrom,95713L,2500L)
    totals <- chromosome_totals(values,x$chrom,draws)
    n <- chromosome_totals(rep(1,nrow(x)),x$chrom,draws)
    estimates <- totals/as.vector(n)
    bounds <- apply(estimates,2L,quantile,probs=c(.025,.975),names=FALSE)
    results[[key]] <- data.table(mark=x$mark[1L],turn=x$turn[1L],subset=key,n=nrow(x),feature=fields,
       mean=colMeans(values),lo=bounds[1L,],hi=bounds[2L,],positive=colSums(values>0))
  }
  rbindlist(results)
}
for (scope in scopes) {
  d <- linked_sites(scope)[strict_inside==TRUE][order(ensembl,center)]
  pairs <- nonoverlapping(d)
  cat(scope,nrow(pairs),"eligible pairs in",uniqueN(pairs$ensembl),"genes\n")
  print(head(pairs))
  panels <- k36_panels(d)
  results <- list()
  for (mark in k36_marks) {
    v <- panels[[mark]]
    changes <- v[,2,]-v[,1,]
    roles <- list(1:2,3:ncol(changes))
    for (turn in 0:1) {
      pick <- roles[[turn+1L]]
      check <- roles[[2L-turn]]
      results[[length(results)+1L]] <- orient(copy(d),pairs,changes,pick,check,mark,turn)
    }
  }
  choices <- rbindlist(results)
  stats <- rbindlist(lapply(results,summarize_pairs))
  print(stats[feature %in% c("held","me3_d")])
  prefix <- file.path(out,paste0("within_gene_",scope))
  write_precise(stats,paste0(prefix,".tsv"))
  write_precise(choices,paste0(prefix,"_pairs.tsv.gz"))
  write_precise(pairs[,.(ensembl,left=d$landmark[a],right=d$landmark[b],distance)],paste0(prefix,"_all_pairs.tsv.gz"))
}
cat("Saved paired positions and held-out contrasts under",out,"\n")
