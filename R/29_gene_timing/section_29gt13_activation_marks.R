# 29_gene_timing/section_29gt13_activation_marks.R
# Do H3K4me3 and H3K27ac responses differ between gene starts and intragenic summits?
# Unit    one age and collection restriction, fragment definition, assay and location
# Inputs  29c12 count matrices and 29gt08 projection weights for the 701 common genes
# Outputs 29_gene_timing/tables/ gene_activity_comparison.tsv and gene_activity_arms.tsv
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt13_activation_marks.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_count_panels.R")
out <- gene_root
d <- fixed_promoters()$sites
assignment <- fread(file.path(out,"gene_cross_weights.tsv.gz"))[scheme=="projection"]
stopifnot(identical(assignment$id10,d$id10))
w <- as.matrix(assignment[,.(high,low)])
draw <- resample_sides(d$chrom)
markers <- c("k4","ac")
analyses <- c("nominal","seven","recent_k4","age_matched_ac")
locations <- c("tss","local","interior")

# 29gt13.1  Recompute signals and subtract before estimating genotype effects ----
# The two preparations use different mice. Share chromosome draws,
# but keep separate sampling variances across the two assays.
measure <- samples <- list()
for (mark in markers) {
  panel <- gene_counts(mark,d)
  samples[[mark]] <- panel$meta
  for (mode in gene_modes) {
    series <- list()
    for (region in locations) {
      y <- gene_count_rate(panel,mode,region,d,per_width_first=TRUE)
      series[[region]] <- between_contrast(y,w,draw,"ratio")
    }
    for (region in c("interior","local")) {
      series[[paste0("tss_minus_",region)]] <- list(
          point=series$tss$point-series[[region]]$point,
          sampled=series$tss$sampled-series[[region]]$sampled)
    }
    measure[[mark]][[mode]] <- series
  }
}
strata <- function(meta) paste(meta$sex,meta$age,meta$collection)
stopifnot(!length(intersect(strata(samples$k4),strata(samples$ac))))

# 29gt13.2  Show the individual age and sex restrictions ----
# For recent_k4 retain only P60 in H3K4me3. For age_matched_ac
# retain H3K27ac replicates 1–3. Seven uses the unmatched H3K4me3
# control as well as all H3K27ac libraries.
select_libraries <- function(label,mark,s) {
  if (label=="seven") return(rep(TRUE,nrow(s)))
  if (mark=="k4" && label=="recent_k4") return(s$age=="P60")
  if (mark=="k4") return(!(s$condition=="ctrl" & s$rep==1L))
  if (label=="age_matched_ac") return(s$rep<=3L)
  rep(TRUE,nrow(s))
}
details <- results <- list()
for (spec in analyses) for (mode in gene_modes) for (area in names(measure$k4[[mode]])) {
  groups <- effects <- genomic <- list()
  sizes <- integer()
  for (mark in markers) {
    meta <- samples[[mark]]
    use <- select_libraries(spec,mark,meta)
    ctrl <- use & meta$condition=="ctrl"
    mut <- use & meta$condition=="mut"
    sizes <- c(sizes,sum(ctrl),sum(mut))
    y <- measure[[mark]][[mode]][[area]]
    control <- y$point[ctrl]
    mutant <- y$point[mut]
    if (spec=="seven") groups <- c(groups,list(mutant,control)) else {
      stopifnot(sum(ctrl)==sum(mut),identical(meta$collection[ctrl],meta$collection[mut]),
                identical(meta$sex[ctrl],meta$sex[mut]))
      groups <- c(groups,list(mutant-control))
    }
    effects[[mark]] <- mean(mutant)-mean(control)
    genomic[[mark]] <- rowMeans(y$sampled[,mut])-rowMeans(y$sampled[,ctrl])
    if (area %in% locations) for (condition in c("ctrl","mut")) {
      index <- if (condition=="ctrl") ctrl else mut
      high <- y$upper[index]
      low <- y$lower[index]
      details[[length(details)+1L]] <- data.table(spec,mode,area,mark,condition,
        n=sum(index),upper=mean(high),lower=mean(low),mean_ratio=mean(log2(high/low)),
        ids=paste(meta$key[index],collapse=","))
    }
  }

  # 29gt13.3  Compare H3K4me3 minus H3K27ac ----
  signs <- if (spec=="seven") c(1,-1,-1,1) else c(1,-1)
  interval <- independent_limits(groups,signs)
  spread <- as.numeric(quantile(genomic$k4-genomic$ac,c(.025,.975),type=7))
  results[[length(results)+1L]] <- data.table(spec,mode,area,k4_ctrl=sizes[1],k4_mut=sizes[2],
    ac_ctrl=sizes[3],ac_mut=sizes[4],k4=effects$k4,ac=effects$ac,effect=effects$k4-effects$ac,
    low=interval[1L],high=interval[2L],chr_low=spread[1L],chr_high=spread[2L])
}
comparisons <- rbindlist(results)
print(comparisons[mode=="map30" & spec=="nominal"])
write_precise(comparisons,file.path(out,"gene_activity_comparison.tsv"))
write_precise(rbindlist(details),file.path(out,"gene_activity_arms.tsv"))
cat("Saved",nrow(comparisons),"differences between active marks in",out,"\n")
