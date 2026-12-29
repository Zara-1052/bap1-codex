# From research/R in mariner_env with BAP1_BINS pointing to the 02b grids.
# Rscript verification/rna/check_19q2.R
# Directly sum each group of twenty consecutive heights with ordinary
# column means, avoiding the cumulative-sum path used by 19q2.
source("shared/measurements.R")
source("shared/precision.R")
source("19_long_genes/regions.R")
base <- "19_long_genes/tables"
out <- "19_long_genes/identity/rescaled"
height_map <- as.data.frame(readRDS("24_offsets/tables/identity/height_map.rds"))
calibration <- read.delim("24_offsets/tables/identity/repeat_tracks.tsv")
overlaps <- read_long(file.path(base,"gene_tiles.tsv.gz"))
versions <- c(recorded=base,exchange=file.path(out,"exchange"),exclude=file.path(out,"exclude"))
gene_values <- lapply(versions,function(path) readRDS(file.path(path,"intervals_unrounded.rds")))
stopifnot(all(vapply(gene_values,function(x) identical(x$gid,gene_values$recorded$gid),TRUE)))
checks <- list()
for (id in unique(calibration$track[calibration$different>0])) {
  variants <- c("recorded",calibration$version[calibration$different>0 & calibration$track==id])
  by_gene <- matrix(NA_real_,nrow(overlaps),length(variants),dimnames=list(NULL,variants))
  for (chr in autosomes) {
    i <- which(overlaps$chrom==chr)
    bins <- read_track(chr,id)
    begin <- overlaps$start[i]%/%50L
    index <- as.vector(outer(1:20,begin,"+"))
    heights <- bins[index]
    for (version in variants) {
      d <- height_map[height_map$track==id & height_map$version==version,]
      stopifnot(!anyDuplicated(d$plotted),all(d$version==version))
      expected <- d$repeated[match(heights,d$plotted)]
      stopifnot(!anyNA(expected))
      by_gene[i,version] <- float32(colMeans(matrix(expected,nrow=20L)))
    }
  }
  rows <- split(seq_len(nrow(by_gene)),overlaps$gid)
  values <- t(vapply(rows,function(ix) colMeans(by_gene[ix,,drop=FALSE]),numeric(length(variants))))
  row <- match(names(rows),gene_values$recorded$gid)
  for (version in variants) {
    difference <- abs(values[,version]-gene_values[[version]][[id]][row])
    checks[[paste(id,version)]] <- data.frame(version,track=id,overlaps=nrow(by_gene),genes=nrow(values),
      maximum=max(difference),unequal=sum(difference!=0),outside=sum(difference>1e-12))
  }
}
result <- do.call(rbind,checks)
write_precise(result,"verification/rna/19q2_heights.tsv")
print(result)
stopifnot(!any(result$outside))
