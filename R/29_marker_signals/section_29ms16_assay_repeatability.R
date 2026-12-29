# 29_marker_signals/section_29ms16_assay_repeatability.R
# Does the inverse H3K27me1 and H3K27me3 relationship survive comparisons between library halves?
# Unit    one correlation or covariance across measured genes with 4,000 chromosome resamples
# Inputs  29ms15 paired signals, gene panels and chromosome draw multiplicities
# Outputs 29_marker_signals/tables/size/ me1_size_overview.tsv and all resampled statistics
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms16_assay_repeatability.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/repeatability.R")
out <- size_root
input <- readRDS(file.path(out,"size_input.rds"))
d <- input$genes
draws <- input$draws

# 29ms16.1  First inspect one correlation across the long expressed genes ----
# Pool the two collection-specific differences for this descriptive
# check. The split covariances in coupling() ask whether the two
# marks remain associated across separate measurements.
example <- d[input$panels$expressed & long]
x <- (example$me1_delta_A+example$me1_delta_B)/2
y <- (example$adult_delta_A+example$adult_delta_B)/2
print(c(me1_repeat=cor(example$me1_delta_A,example$me1_delta_B),
        me3_repeat=cor(example$adult_delta_A,example$adult_delta_B),pooled=cor(x,y)))

# 29ms16.2  Use identical chromosome draws within and between lengths ----
# Keep the fitted edgeR associations only when every retained gene
# has a fitted value for each mark. A rank is fixed before resampling.
estimates <- distributions <- list()
for (panel in names(input$panels)) {
  selected <- input$panels[[panel]]
  sizes <- list(long=selected & d$long,short=selected & !d$long)
  values <- list()
  for (label in names(sizes)) {
    i <- sizes[[label]]
    g <- d[i]
    if (nrow(g)<30L) stop("Fewer than 30 genes at ",panel," ",label)
    w <- rep(1/nrow(g),nrow(g))
    v <- as.matrix(g[,..size_columns])
    answer <- coupling(v,w,g$chrom,draws)
    if (all(g$co_measured)) {
      coefficients <- cbind(g$me1,g$adult,rank(g$me1),rank(g$adult))
      z <- block_moments(coefficients,w,g$chrom,draws)
      answer$fitted_pearson <- correlation(z,1,2)
      answer$fitted_rank <- correlation(z,3,4)
      stopifnot(abs(answer$fitted_rank[1L]-cor(g$me1,g$adult,method="spearman"))<1e-9)
    }
    values[[label]] <- answer
  }
  shared <- intersect(names(values$long),names(values$short))
  values$difference <- Map(`-`,values$long[shared],values$short[shared])
  sizes$difference <- selected

  # 29ms16.3  Report invalid and out-of-range scaled correlations ----
  # A nonpositive repeat covariance gives no reliability estimate.
  # Keep the number outside the unit interval as a separate diagnostic.
  for (label in names(values)) {
    i <- sizes[[label]]
    tag <- data.table(panel=panel,size=label,n=sum(i),n_long=sum(sizes$long),n_short=sum(sizes$short),
       median_1=if (label=="difference") NA_real_ else median(d$me1_mean_count[i]),
       median_3=if (label=="difference") NA_real_ else median(d$adult_mean_count[i]))
    for (metric in names(values[[label]])) {
      result <- values[[label]][[metric]]
      estimates[[length(estimates)+1L]] <- cbind(tag,size_interval(result,metric))
      distributions[[paste(panel,label,metric)]] <- result
    }
  }
}
overview <- rbindlist(estimates)
print(overview[panel=="expressed" & metric %in% c("pearson","repeat_me1","repeat_me3","latent_cross"),
             .(size,metric,estimate,low,high,valid,outside)])
write_precise(overview,file.path(out,"me1_size_overview.tsv"))
saveRDS(distributions,file.path(out,"size_overview_draws.rds"))
cat("Saved",nrow(overview),"assay repeatability summaries in",out,"\n")
