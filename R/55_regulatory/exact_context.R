# 55_regulatory/exact_context.R
# Combine sequence and four control measurements. Return matched CpG
# mass on the original dyad order plus the number of supported cells.
same_context <- function(base,arm,word,profile,width) {
  levels <- 100 %/% width
  cell <- as.numeric(word)
  for (j in seq_len(ncol(profile))) {
    observed <- round(profile[,j]*1e8)/1e8
    cell <- levels*cell+pmin(floor(observed/width),levels-1L)
  }
  id <- match(cell,sort(unique(cell)))
  mass <- rowsum(cbind(base*!arm,base*arm),id)
  overlap <- pmin(mass[,1],mass[,2])
  denominator <- mass[cbind(id,as.integer(arm)+1L)]
  keep <- denominator>0
  w <- numeric(length(base))
  w[keep] <- base[keep]*(overlap[id[keep]]/denominator[keep])
  stopifnot(max(abs(rowsum(cbind(w*!arm,w*arm),id)-overlap))<1e-10)
  list(weight=w,cells=sum(overlap>0))
}
