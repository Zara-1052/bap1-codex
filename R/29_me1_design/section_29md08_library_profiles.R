# 29_me1_design/section_29md08_library_profiles.R
# Do read depth, composition and selected regions vary together in the eight preparations?
# Unit    a physical library or library pair in one normalization and selection
# Inputs  29md01 assay matrices, 29md02 exposure factors and full-model FDR values
# Outputs 29_me1_design/tables/ library properties, correlations, measurement masks and normalization vectors
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md08_library_profiles.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/library_panel.R")
out <- me1_root
conditions <- c("all","tested","archive","date_adjusted_calls")
properties <- correlations <- list()

# 29md08.1  Reconstruct the four denominators and two selection histories ----
# The median ratio uses only positions positive in all eight
# libraries. Archive selection uses the earlier gene-body
# test, whereas the newer calls adjust for date and sex.
for (region in c("ref_raw","coding")) {
  panel <- me1_selection(region)
  y <- panel$counts
  s <- panel$samples
  keep <- panel$sets
  factors <- panel$size
  print(colSums(keep[,..conditions]))
  write_precise(keep,file.path(out,paste0("pca_regions_",region,".tsv.gz")))
  write_precise(cbind(s[,.(key)],as.data.table(factors)),file.path(out,paste0("pca_scales_",region,".tsv")))
  for (i in seq_len(nrow(s))) {
    x <- as.numeric(y[,i])
    top <- as.numeric(quantile(x,.99))
    sample <- s[i,.(key,condition,age,sex,collection,raw_pairs,retained=all_pairs,autosomes,map30,
         distinct=unique,median_length,route=source,map30_fraction=map30/raw_pairs,
         unique_fraction=unique/map30,reported_density=sum(x)/map30)]
    support <- data.table(zeros=sum(x==0),median=median(x),p99=top,above_p99_fraction=sum(x[x>=top])/sum(x),
          assigned=sum(x),molecule_weight=sum(x*x)/sum(x)^2)
    properties[[length(properties)+1L]] <- cbind(region=region,sample,support,
         as.data.table(as.list(setNames(vapply(factors,function(v)v[i],0),paste0("scale_",names(factors))))))
  }

  # 29md08.2  Compare all 28 pairs before and after centering each region ----
  # Centered correlations remove gene-to-gene variation common
  # to all libraries. They need not have the same sign as the
  # correlations between raw log count profiles.
  for (scale_name in scales) for (selection in conditions) {
    selected <- keep[[selection]]
    scaled <- sweep(y[selected,],2L,factors[[scale_name]],"/")
    level <- log2(scaled+.5)
    centered <- level-rowMeans(level)
    pairs <- combn(seq_len(nrow(s)),2L)
    i <- pairs[1L,]
    j <- pairs[2L,]
    difference <- level[,i]-level[,j]
    correlations[[length(correlations)+1L]] <- data.table(scope=region,normalization=scale_name,selection,
            left=s$key[i],right=s$key[j],same_date=s$collection[i]==s$collection[j],
            same_genotype=s$condition[i]==s$condition[j],pearson=cor(level)[cbind(i,j)],
            residual=cor(centered)[cbind(i,j)],euclidean=sqrt(colMeans(difference^2)))
  }
}
library_summary <- rbindlist(properties)
print(library_summary[region=="coding",.(key,raw_pairs,map30,zeros,scale_depth,scale_TMM)])
write_precise(library_summary,file.path(out,"me1_library_properties.tsv"))
write_precise(rbindlist(correlations),file.path(out,"me1_library_correlations.tsv"))
cat("Saved sample properties and pairwise correlations in",out,"\n")
