# 65_gst_runs/section_65gc05_other_genotype.R
# Does the replication exceed a one-versus-two comparison after allowing for peak strength?
# Unit    An eligible age region with matched peak strength and its single-library contrasts.
# Inputs  65gc01 age keys, 65gc03 ratios, 65gc04 strength, original normalized CSVs.
# Outputs 65_gst_runs/tables/ partial_slopes.tsv, peer_slopes.tsv,
#         strength_changes.tsv and age_models/*/strength_links.rds.
# From research/R in mariner_env on EC2 run
# Rscript 65_gst_runs/section_65gc05_other_genotype.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dplyr)
})
source("65_gst_runs/input_tables.R")
source("65_gst_runs/age_ratios.R")
all_samples <- list(ctrl=age_counts("ctrl"),mut=age_counts("mut"))

# 1. For a query window, use the longest overlap with a window in the
# other genotype. First reproduce interpreting the printed starts as
# 0-based, then use the full 1-based closed ranges. Track unmatched
# windows and multiple candidates before discarding any rows.
match_strength <- function(query,other,closed) {
  as_peak <- function(x) GRanges(x$seqnames,IRanges(x$start+as.integer(!closed),x$end))
  q <- as_peak(query)
  o <- as_peak(other)
  h <- findOverlaps(q,o)
  i <- queryHits(h)
  j <- subjectHits(h)
  bp <- pmin(end(q)[i],end(o)[j])-pmax(start(q)[i],start(o)[j])+1L
  edges <- data.frame(i,j,bp)
  edges <- edges[order(edges$i,edges$j),]
  # The historical descending quicksort reverses the input and
  # output around the ascending operation. R retains the tie flags.
  np <- reticulate::import("numpy",convert=FALSE)
  order0 <- reticulate::py_to_r(np$argsort(np$array(rev(edges$bp),dtype="int64"),kind="quicksort"))
  k <- nrow(edges)-rev(as.integer(order0))
  stopifnot(all(diff(edges$bp[k])<=0))
  best <- edges[k[!duplicated(edges$i[k])],]
  stable <- edges[order(edges$i,-edges$bp,edges$j),]
  first <- stable[!duplicated(stable$i),]
  j <- match(seq_len(nrow(query)),best$i)
  scores <- best$bp[match(edges$i,best$i)]
  selected <- data.frame(i=seq_len(nrow(query)),other=best$j[j],overlap=best$bp[j],
    n=tabulate(edges$i,nbins=nrow(query)),n_equal=tabulate(edges$i[edges$bp==scores],nbins=nrow(query)),
    first=first$j[match(seq_len(nrow(query)),first$i)])
  print(table(selected$n,selected$n_equal))
  list(edges=edges,selected=selected)
}

# 2. Standardize strength within each available set. Matching on
# the other genotype can exclude a region entirely. Compare the
# partial slope to an unadjusted slope using exactly those rows.
summary <- peers <- changes <- list()
for (g in names(all_samples)) {
  folder <- file.path(run_tables,"age_models",g)
  same <- all_samples[[g]]
  other <- all_samples[[setdiff(names(all_samples),g)]]
  strength <- read_gst("strength.rds",folder)$membership
  null <- read_gst("age_ratios.rds",folder)$null
  windows <- same$regions[strength$row,key]
  raw <- match_strength(windows,other$regions,FALSE)
  closed <- match_strength(windows,other$regions,TRUE)
  before <- raw$selected$other
  after <- closed$selected$other
  affected <- is.na(before)!=is.na(after) | (!is.na(before) & !is.na(after) & before!=after)
  changes[[g]] <- data.frame(genotype=rep(g,sum(affected)),windows[affected,],before=before[affected],
                                  after=after[affected],row.names=NULL)
  all_strength <- log2(rowMeans(other$x)+1)
  young_strength <- log2(rowMeans(other$x[,c(other$groups$p13,other$groups$p12)])+1)
  sites <- list()
  mappings <- list(historical=before,closed=after,closed_first=closed$selected$first)
  for (rule in names(mappings)) {
    indices <- mappings[[rule]]
    proxies <- list(p90=strength$S,othergen=all_strength[indices],otheryoung=young_strength[indices])
    for (name in names(proxies)) {
      proxy <- proxies[[name]]
      use <- !is.na(proxy)
      S <- proxy[use]
      decile <- strength_deciles(S)
      D <- strength$D[use]
      W <- strength$W[use]
      observed <- within_strength(D,W,decile)
      selected <- D>1
      key_id <- paste(g,rule,name)
      sites[[key_id]] <- data.frame(row=strength$row[use],S,decile)

      # 3. At P13, the original partial comparison makes the single
      # sample play the younger role. This reverses those 30 null W
      # signs compared with 65gc03. Retain both orientations below.
      nulls <- t(vapply(seq_len(ncol(null$d)),function(i) {
        within_strength(null$d[use,i],null$w[use,i],decile)
      },c(slope=0,r=0)))
      orientation <- ifelse(null$key$run=="260226",-1,1)
      b <- nulls[,"slope"]*orientation
      r <- nulls[,"r"]*orientation
      peers[[key_id]] <- data.frame(genotype=g,coordinates=rule,strength=name,null$key,
          slope_single=nulls[,"slope"],r_single=nulls[,"r"],slope=b,r=r,row.names=NULL)
      summary[[key_id]] <- data.frame(genotype=g,coordinates=rule,strength=name,n=sum(use),
          raw_slope=slope(D,W),partial_slope=observed["slope"],partial_r=observed["r"],
          null_partial_slope_min=min(b),null_partial_slope_max=max(b),null_partial_slope_median=median(b),
          null_partial_r_max=max(r),n_D_gt1=sum(selected),W_pos_at_D_gt1=mean(W[selected]>0),
          strength_matched_baseline=matched_rate(selected,W>0,decile),
          single_minus_pair_min=min(nulls[,"slope"]),single_minus_pair_max=max(nulls[,"slope"]),
          row.names=NULL)
    }
  }
  saveRDS(list(query=windows,raw=raw,closed=closed,strata=sites),file.path(folder,"strength_links.rds"))
}
estimates <- bind_rows(summary)
print(estimates[,1:9],row.names=FALSE)
write_precise(estimates,file.path(run_tables,"partial_slopes.tsv"))
write_precise(bind_rows(peers),file.path(run_tables,"peer_slopes.tsv"))
write_precise(bind_rows(changes),file.path(run_tables,"strength_changes.tsv"))
cat("Saved",nrow(estimates),"comparisons and",nrow(bind_rows(changes)),"changed links in",run_tables,"\n")
