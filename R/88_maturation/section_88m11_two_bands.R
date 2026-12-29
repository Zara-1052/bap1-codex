# 88_maturation/section_88m11_two_bands.R
# Is the 12-class result due to requiring a third, unused band?
# Unit: a shared core-minus-outer contrast over the 12-class dyad grid.
# Inputs: 88m01 primary assignments, 88m04 c12_depth5 windows and 88m06 draws.
# Outputs: tables/two_band_levels.tsv and two_band_bounds.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m11_two_bands.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/reference_ranges.R")
x <- load_mature("cg") %>% filter(coverage=="c12_depth5",core_n>0,outer_n>0)
panel <- load_mature("panel")
weights <- load_mature("weights") %>% filter(row %in% x$row)
ids <- read_mature("figure_ids")
draws <- load_mature("chromosome_draws")
profiles <- c(mature_cells,"P7","P21","P12_C","adult_C","adult_M")

# 1. Relax only the middle-band requirement, without changing the
# retained cytosines. All class choices use the same windows here.
cat(nrow(x),"windows with a core and outer band,",sum(x$mid_n>0),"with all three\n")
levels <- estimates <- list()
for (name in c("raw_U","original")) {
  assignments <- list()
  for (sc in ids$assignment) {
    cells <- weights[weights$assignment==sc & weights$comparison==name,]
    lab <- profile_labels(ids,sc,"cg")
    columns <- c(mature_cells,"P7","P21",lab[c("P12_C","adult_C","adult_M")])
    results <- list()
    for (arm in c("KR","Ac")) {
      s <- cells[cells$group==arm,]
      d <- x[match(s$row,x$row),]
      chrom <- panel$chr_n[match(s$row,panel$row)]
      core <- as.matrix(d[paste0("core_",columns)])
      outer <- as.matrix(d[paste0("outer_",columns)])
      shift <- float32(core-outer)
      colnames(shift) <- profiles
      means <- resampled_means(chromosome_sums(shift,s$w,chrom),draws)
      levels[[length(levels)+1L]] <- data.frame(panel=name,assignment=sc,arm,n=nrow(s),
                ess=sum(s$w)^2/sum(s$w^2),mass=sum(s$w),core_n=sum(d$core_n),outer_n=sum(d$outer_n),
                as.list(means[1,]))
      results[[arm]] <- means
    }
    assignments[[sc]] <- results$Ac-results$KR
  }

  # 2. The follow-up uses the observed positive orientation. Compare
  # the signed mean change with the average of assignment ranges.
  for (k in c(1,7,12)) {
    allowed <- c(mature_cells[seq_len(k)],"P7","P21","P12_C","adult_C")
    observed <- rowMeans(sapply(assignments,function(a) a[,"adult_M"]-a[,"adult_C"]))
    span <- rowMeans(sapply(assignments,function(a) {
      y <- a[,allowed]
      matrixStats::rowMaxs(y)-matrixStats::rowMins(y)
    }))
    quantities <- list(observed=observed,span=span,excess=observed-span)
    for (metric in names(quantities))
       estimates[[length(estimates)+1L]] <- data.frame(panel=name,mature=k,metric,
                                                     bootstrap_summary(quantities[[metric]]))
  }
}
bounds <- bind_rows(estimates)
print(bounds)
write_precise(bind_rows(levels),file.path(mature_tables,"two_band_levels.tsv"))
write_precise(bounds,file.path(mature_tables,"two_band_bounds.tsv"))
cat(nrow(bounds),"two-band results in",mature_tables,"\n")
