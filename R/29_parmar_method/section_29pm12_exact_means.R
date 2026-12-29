# 29_parmar_method/section_29pm12_exact_means.R
# Does a bin-free mean or a count of fragments support the direction?
# Unit    one adult region, measured as exact integrated signal or a midpoint count
# Inputs  29pm03 means, 29pm04 counts, 29pm09 denominators, 29pm10 design
# Outputs 24 exact-mean fits, two midpoint fits and call memberships
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm12_exact_means.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("29_parmar_method/adult_comparisons.R")
dest <- file.path(out,"fits")
design <- readRDS(file.path(dest,"adult_design.rds"))
mutant <- design[,"mut"]==1
libs <- rownames(design)
normalizers <- fread(file.path(out,"normalizers.tsv"))
stopifnot(identical(normalizers$lib,libs))
measurements <- readRDS(file.path(out,"measurements.rds"))
regions <- fread(file.path(out,"eligibility.tsv.gz"))
shifts <- c(-.25,.05,.10,.15,.20,.25)

# 29pm12.1  Replace equal weights across scaled bins with equal weights per base ----
# The independent review also compared unmasked and readable
# autosomal totals. Here the average library total is arithmetic.
# Its common multiplier cancels from every mutant-control ratio.
mean_counts <- mid_counts <- list()
for (panel in c("me3late","pcgenes")) {
  i <- which(regions$set==panel & regions$keep_mean)
  auto <- regions$location[i]=="autosome"
  raw <- measurements$mean[i,]
  rownames(raw) <- region_id(regions[i])
  total <- normalizers$track_total
  all_bins <- normalizers$all_autosomal
  scales <- list(percentile=raw,depth_readable=sweep(raw,2L,total/mean(total),"/"),
        depth_all_chr1_19=sweep(raw,2L,all_bins/mean(all_bins),"/"))
  inputs <- list()
  for (name in names(scales)) {
    inputs[[name]] <- scales[[name]]
    inputs[[paste0(name,"_autosomes")]] <- scales[[name]][auto,]
  }
  for (value in shifts) {
    x <- scales$depth_readable
    x[,mutant] <- x[,mutant]*2^value
    inputs[[sprintf("depth_readable_c%+.2f",value)]] <- x
  }
  results <- list()
  for (name in names(inputs)) {
    x <- inputs[[name]]
    results[[name]] <- adult_effect(x,design)
    # In this review the coefficient determines the up/down counts.
    # The stricter 1.5-fold filter still uses the ratio of means.
    mean_counts[[paste(panel,name)]] <- coefficient_summary(results[[name]],x,panel,name)
  }
  saveRDS(list(inputs=inputs,models=results),file.path(dest,paste0(panel,"_mean.rds")))

  # 29pm12.2  Move to autosomal raw midpoints per million ----
  # A midpoint contributes once, independent of fragment span.
  # Keep every nonempty region even if a single animal has no reads.
  r <- fread(file.path(out,paste0(panel,"_fragment_counts.tsv.gz")))
  counts <- as.matrix(r[,..libs])
  rownames(counts) <- region_id(r)
  positive <- rowSums(counts)>0
  midpoints <- sweep(counts[positive,],2L,normalizers$midpoints/1e6,"/")
  effect <- adult_effect(midpoints,design)
  label <- "fragment_count_per_million_unique_q30"
  mid <- coefficient_summary(effect,midpoints,paste0(panel,"_autosomes"),label)
  mid[,c("median_limma_logFC","log2_ratio_summed"):=NULL]
  mid[,median_counts_ctrl:=median(rowMeans(counts[positive,!mutant]))]
  mid[,rows_with_any_zero:=sum(effect$n_zero>0)]
  mid_counts[[panel]] <- mid
  print(effect[is.na(adj.P.Val),.(untested=.N,n_lacking_both=sum(n_zero==12))])
  saveRDS(list(input=midpoints,model=effect),file.path(dest,paste0(panel,"_midpoint.rds")))
}
means <- rbindlist(mean_counts)
fragments <- rbindlist(mid_counts)
print(means[,.(set,scale,n_tested,down,up,median_FC)])
print(fragments)
write_precise(means,file.path(dest,"mean_calls.tsv"))
write_precise(fragments,file.path(dest,"fragment_calls.tsv"))
cat("Saved independent region definitions and model inputs in",dest,"\n")
