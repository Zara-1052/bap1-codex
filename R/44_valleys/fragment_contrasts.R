# 44_valleys/fragment_contrasts.R
# Estimate a genomic contrast within each assayed library, then compare
# mutant and control libraries. Avoid treating assignment splits as mice.
source("44_valleys/peak_fragments.R")
source("20_fragments/library_contrasts.R")

# Inputs are weighted summit IDs and a summit by window by library array.
# Return per-library measurements for one control assignment and filter.
within_library <- function(w,block,samples,used,method) {
  weights <- rbind(w$gain_weight,w$below_weight)
  index <- match(w$x_index+1L,used)
  stopifnot(!anyNA(index))
  tag <- data.frame(early=w$early[1],late=w$late[1],model=w$model[1],
                    ess1=1/sum(weights[1,]^2),ess0=1/sum(weights[2,]^2))
  rates <- logged <- list()
  for (region in names(windows)) {
    v <- matrix(block[index,region, ],nrow=length(index))
    rates[[region]] <- weights %*% v
    # Measure local signal at a common 401 bp width before offsetting.
    logged[[region]] <- weights %*% log2(v*(401/windows[region])+.25)
    stopifnot(min(rates[[region]])>0)
  }
  rows <- list()
  for (region in names(windows)) {
    a <- log2(rates[[region]])
    b <- logged[[region]]
    signals <- list(rate_gain=a[1, ],rate_below=a[2, ],ratio=a[1, ]-a[2, ],
                    log_gain=b[1, ],log_below=b[2, ],mean_log_diff=b[1, ]-b[2, ])
    if (region!="flank") {
      z <- log2(rates[[region]]/rates$flank)
      signals$enrichment <- z[1, ]-z[2, ]
      signals$enrich_gain <- z[1, ]
      signals$enrich_below <- z[2, ]
    }
    rows[[region]] <- data.frame(samples[c("sample","assay","gt","collection")],tag,
      window=region,filter=method,statistic=rep(names(signals),each=nrow(samples)),
      value=unlist(signals,use.names=FALSE),row.names=NULL)
  }
  dplyr::bind_rows(rows)
}

# Estimate all endpoints for one assay with one shared model matrix.
# Keep the excluded H3K4me3 library in the raw table for inspection.
sample_comparisons <- function(libraries) {
  keep <- libraries$sample!="SRR37101533"
  x <- libraries[keep, ]
  y <- tidyr::pivot_wider(x[c("assay","model","window","filter","statistic","sample","value")],
                           names_from=sample,values_from=value)
  samples <- unique(x[c("sample","collection","gt")])
  stopifnot(!anyDuplicated(samples$sample),all(rowSums(table(samples$collection,samples$gt))>0))
  measured <- t(as.matrix(y[samples$sample]))
  mutant <- samples$gt=="mut"
  if (x$assay[1]=="ring_extra") {
    # One library per condition supports a difference only.
    stopifnot(nrow(samples)==2L,sum(mutant)==1L)
    test <- data.frame(n_mut=1L,n_ctrl=1L,mut=measured[mutant, ],wt=measured[!mutant, ],
                       delta=measured[mutant, ]-measured[!mutant, ])
  } else {
    test <- as.data.frame(contrast_libraries(measured,mutant,samples$collection))
  }
  dplyr::bind_cols(y[c("assay","model","window","filter","statistic")],test)
}
