# 19_long_genes/component_statistics.R
# Shared models for 19m–n. Rows are genes. Each assay keeps its own
# replicate columns. No RNA-to-DNA donor matching is assumed.
rna_sources <- c("intron","junction","exon","salmon")
targets <- c("share","total","ac","PC1","enh","gene")
basic <- c("log_length","density","log_bp","log_junctions","mean_intron","mean_junction","mean_exon","mean_salmon")
external <- c("normal_ex","P7_ex","P14_ex","adult_GC_defined_specificity","d4_signal","d8_signal","d14_signal")
extra <- c("adult_ac_mean","adult_ub_mean","adult_PC1_mean","adult_enh_mean","adult_atac_mean")
component_residuals <- function(values,design) {
  y <- sweep(as.matrix(values),2,colMeans(values),"-")
  if (!ncol(design)) return(y)
  x <- sweep(as.matrix(design),2,colMeans(design),"-")
  x <- sweep(x,2,sqrt(colMeans(x^2)),"/")
  d <- svd(x,nv = 0L)
  stopifnot(all(d$d > max(d$d)*1e-9))
  y-d$u %*% crossprod(d$u,y)
}
# Columns are independent pair contrasts under the working noise model.
# Off-diagonal covariances estimate their shared between-gene variation.
# The second calculation subtracts within-gene noise from the observed
# variance of gene means. Both use the same genes-minus-one divisor.
repeat_signal <- function(contrasts) {
  covariance <- cov(contrasts)
  signal <- mean(covariance[upper.tri(covariance)])
  x <- sweep(contrasts,2,colMeans(contrasts),"-")
  across_genes <- var(rowMeans(x))
  noise <- sum(matrixStats::rowVars(x))/((nrow(x)-1)*ncol(x))
  stopifnot(abs(signal-(across_genes-noise)) < 1e-11)
  c(signal_variance = signal,repeat_fraction = signal/across_genes)
}
# Each returned value has a method, outcome and measurement. Keep the
# direct correlation difference on the exact same genes for each outcome.
component_association <- function(values,design) {
  all <- do.call(cbind,unname(values))
  residual <- component_residuals(all,design)
  first <- 1L
  d <- list()
  for (name in names(values)) {
    last <- first+ncol(values[[name]])-1L
    d[[name]] <- residual[,first:last,drop = FALSE]
    first <- last+1L
  }
  combine <- function(names) vapply(d[names],rowMeans,numeric(nrow(residual)))
  x <- combine(rna_sources)
  y <- combine(targets)
  rows <- list()
  save <- function(method,target,values) {
    data.frame(method,outcome = target,measure = names(values),value = unname(values))
  }
  with_gaps <- function(v) {
    gaps <- v[1]-v[-1]
    names(gaps) <- paste0("intron_minus_",names(v)[-1])
    c(v,gaps)
  }
  for (method in c("pearson","rank")) {
    r <- cor(x,y,method = if (method == "rank") "spearman" else "pearson")
    for (target in targets) rows[[length(rows)+1L]] <- save(method,target,with_gaps(r[,target]))
  }
  # In the full partial comparison condition introns on the other three
  # RNA measures, and each other measure on introns. The two-way version
  # conditions only on the other member of the intron/junction pair.
  for (method in c("partial","pair_partial")) {
    keys <- if (method == "partial") rna_sources else rna_sources[1:2]
    for (key in keys) {
      conditioning <- if (key == "intron") keys[-1] else "intron"
      z <- x[,conditioning,drop = FALSE]
      first <- component_residuals(x[,key,drop = FALSE],z)
      second <- component_residuals(y,z)
      rows[[length(rows)+1L]] <- data.frame(method,outcome = targets,measure = key,
                                         value = as.numeric(cor(first,second)))
    }
  }
  variance <- list()
  for (key in c(rna_sources,"share","total")) {
    measure <- repeat_signal(d[[key]])
    variance[[key]] <- measure[["signal_variance"]]
    rows[[length(rows)+1L]] <- save("between_pairs",key,measure)
  }
  for (target in c("share","total")) {
    scaled <- vapply(rna_sources,function(key) {
      if (min(variance[[target]],variance[[key]]) <= 0) return(NA_real_)
      mean(cov(d[[key]],d[[target]]))/sqrt(variance[[target]]*variance[[key]])
    },numeric(1))
    estimate <- with_gaps(scaled)
    rows[[length(rows)+1L]] <- save("scaled_covariance",target,estimate[is.finite(estimate)])
  }
  dplyr::bind_rows(rows)
}
