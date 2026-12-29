# 29_specificity/grid_profiles.R
# Aligned 4,000 bp windows use four complete one-kb tiles.
# A per-track autosomal mean supplies the normalization for ChIP.
source("29_specificity/reference_panels.R")
tiles <- fread(file.path(public_root,"chip_tiles.tsv"),integer64="double")
regenerated <- tiles[original==TRUE,gsm]
public_window <- function(x,track) {
  receipt <- tiles[gsm==track]
  path <- file.path(chip_archive,paste0(track,".npz"))
  stopifnot(nrow(receipt)==1L,receipt$mean>0,fingerprint(path)==receipt$product_sha)
  value <- numeric(nrow(x))
  for (chr in unique(x$chrom)) {
    i <- which(x$chrom==chr)
    z <- chip_tiles(track,chr,regenerated)
    start <- x$start[i]%/%1000L+1L
    stopifnot(all(start>=1L & start+3L<=length(z)))
    value[i] <- mean_four(z[start],z[start+1L],z[start+2L],z[start+3L])
  }
  stopifnot(all(is.finite(value)),min(value)>=0)
  value/receipt$mean
}
add_public <- function(x,tracks) {
  target <- copy(x)
  for (track in tracks) {
    target[,(track):=public_window(x,track)]
    cat(track,"mean normalized local intensity",mean(target[[track]]),"\n")
  }
  target
}
