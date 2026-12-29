# 29_parmar_method/section_29pm10_genotype_effects.R
# How many adult H2AK119ub decreases remain after matching total coverage?
# Unit    one full-width BED region in six controls and six mutants
# Inputs  29pm03 scaled sums, 29pm09 depth factors and 24e3 fragment coverage
# Outputs per-region fits, decisions, inputs, sample design and each scale's call counts
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm10_genotype_effects.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("29_parmar_method/adult_comparisons.R")
scale_info <- fread(file.path(out,"normalizers.tsv"))
regions <- fread(file.path(out,"eligibility.tsv.gz"))
plotted <- readRDS(file.path(out,"measurements.rds"))$precise
coverage <- readRDS("24_scale/tables/trace/region_sums.rds")$frag_q30u
libs <- scale_info$lib
genotype <- factor(scale_info$genotype,levels=c("ctrl","mut"))
design <- model.matrix(~0+genotype)
rownames(design) <- libs
colnames(design) <- levels(genotype)
stopifnot(identical(libs,colnames(plotted)))
dest <- file.path(out,"fits")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)

# 29pm10.1  Inspect one peak and both choices of denominator ----
# The tested effect is mutant minus control on the log2 scale.
# The displayed effect uses the arithmetic mean of each group.
# Inspect the distinction before calculating the rest of the panel.
peaks <- plot_matrix(plotted,regions,"me3late")
depth <- sweep(peaks,2L,scale_info$depth_factor,"*")
animal <- data.table(lib=libs,genotype=genotype,scaled=peaks[1,],
                    factor=scale_info$depth_factor,equal_total=depth[1,])
print(design)
print(animal)
print(animal[,.(mean_log=mean(log2(scaled)),log_mean=log2(mean(scaled)),
               adjusted_mean_log=mean(log2(equal_total))),by=genotype])
on_plot <- adult_effect(peaks,design)
on_depth <- adult_effect(depth,design)
print(rbind(on_plot[1],on_depth[1]))
write_precise(animal,file.path(dest,"first_peak.tsv"))
saveRDS(design,file.path(dest,"adult_design.rds"))

# 29pm10.2  Repeat for gene spans and the alternative region definitions ----
# The original comparison keeps repeated coordinates. A second fit
# retains only the first copy. Autosomal restriction addresses dosage.
# Fragment coverage in 24e3 used the slightly smaller, subtracted late
# BED. Its denominator counts covered readable bins across the genome.
summaries <- shifts <- changes <- list()
for (panel in c("me3late","pcgenes")) {
  rows <- regions[set==panel & keep==TRUE]
  x <- plot_matrix(plotted,regions,panel)
  y <- sweep(x,2L,scale_info$depth_factor,"*")
  inputs <- list("percentile (lab tracks)"=x,"depth (equal track total)"=y)
  if (any(rows$duplicate)) {
    inputs[["percentile, unique coords"]] <- x[!rows$duplicate,]
    inputs[["depth, unique coords"]] <- y[!rows$duplicate,]
  }
  auto <- rows$location=="autosome"
  inputs[["percentile, chr1-19"]] <- x[auto,]
  inputs[["depth, chr1-19"]] <- y[auto,]
  f <- as.data.table(coverage[[panel]])
  counts <- as.matrix(f[,..libs])
  rownames(counts) <- region_id(f)
  nonempty <- rowSums(counts)>0
  inputs[["depth (fragment q30u, 50bp bin sums)"]] <-
             sweep(counts[nonempty,],2L,scale_info$coverage_factor,"*")
  print(data.table(panel=panel,all_covered=nrow(counts),positive=sum(nonempty)))
  results <- list()
  for (label in names(inputs)) {
    values <- inputs[[label]]
    d <- if (panel=="me3late" && label==names(inputs)[1]) on_plot else
         if (panel=="me3late" && label==names(inputs)[2]) on_depth else adult_effect(values,design)
    results[[label]] <- d
    summaries[[paste(panel,label)]] <- call_summary(d,values,panel,label)
  }
  saveRDS(list(inputs=inputs,models=results),file.path(dest,paste0(panel,".rds")))
  table <- rbindlist(results,idcol="scale")
  fields <- table[,.(region,scale,FC_ratio_of_means,limma_logFC=logFC,AveExpr,t,P.Value,adj.P.Val,
                       n_zero,decision,strong,se,residual_df,total_df)]
  write_precise(fields,file.path(dest,paste0(panel,"_region_results.tsv.gz")))

  # 29pm10.3  Which rows escape a constant shift? ----
  # On the log scale the same offset applies to every fully observed
  # region. Omitting a zero changes the animals entering that estimate.
  first <- results[[1L]]
  second <- results[[2L]]
  stopifnot(identical(first$region,second$region))
  deltas <- data.table(panel=panel,region=first$region,zeroes=first$n_zero,
             coefficient=second$logFC-first$logFC,ratio=second$FC_ratio_of_means-first$FC_ratio_of_means,
             original=first$decision,equal_total=second$decision)
  shifts[[panel]] <- deltas
  changes[[panel]] <- deltas[,.N,by=.(panel,original,equal_total)]
  print(deltas[,.(mean=mean(coefficient,na.rm=TRUE),sd=sd(coefficient,na.rm=TRUE),
      median_ratio=median(ratio,na.rm=TRUE),min_ratio=min(ratio,na.rm=TRUE),max_ratio=max(ratio,na.rm=TRUE))])
  print(deltas[,.(rows=.N,median=median(coefficient,na.rm=TRUE),sd=sd(coefficient,na.rm=TRUE)),by=.(zeroes>0)])
}
counts <- rbindlist(summaries)
print(counts[,.(regions,scale,n_tested,down_adjP05,up_adjP05,median_FC_ratio_of_means)])
write_precise(counts,file.path(dest,"call_summary.tsv"))
write_precise(rbindlist(shifts),file.path(dest,"changes.tsv.gz"))
write_precise(rbindlist(changes),file.path(dest,"decision_counts.tsv"))
cat("Saved measured adult effects and model inputs in",dest,"\n")
