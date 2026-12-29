# 29_gene_timing/gene_positions.R
# Use the adult public H3K27me3 order and all six K36me2 pairs,
# including pair 4 available separately in the disjoint interior.
source("29_gene_timing/timing_weights.R")
gene_marks <- list(adult=c("me3","ac","ub","k36me2","k36me3","atac","z","ring"),
                   P12=c("me3","ac","ub"))
change_marks <- c("me3","ac","ub","k36me2","atac","z")
gene_track <- function(age,mark) {
  if (mark=="me3") return(age_tracks(age))
  if (mark=="k36me2") return(k36_ids)
  c(track_key(age,mark,"ctrl"),track_key(age,mark,"mut"))
}
gene_tracks <- lapply(names(gene_marks),function(age) {
  labels <- gene_marks[[age]]
  setNames(lapply(labels,function(mark)gene_track(age,mark)),labels)
})
names(gene_tracks) <- names(gene_marks)
profile_genes <- function() readRDS(file.path(gene_root,"position_profiles.rds"))
fixed_promoters <- function() {
  inputs <- profile_genes()
  i <- inputs$masks$tss & inputs$masks$interior
  d <- inputs$sites[i]
  stopifnot(!anyDuplicated(d$id10),!anyDuplicated(d$ensembl))
  raw <- inputs$counts[i,]
  profiles <- lapply(inputs$profiles,function(x)x[i,,drop=FALSE])
  list(sites=d,counts=raw,profiles=profiles,meta=inputs$meta,design=inputs$design)
}
# Restricting a fitted model to common genes is not equivalent to
# selecting quartiles and re-estimating orientation in that subset.
expressed_weights <- function(d) {
  source <- fread(file.path(gene_root,"timing_gene_weights.tsv.gz"))[contrast=="expressed"]
  x <- source[match(d$landmark,landmark)]
  stopifnot(identical(d$id10,x$id10),identical(d$id25,x$id25))
  as.matrix(x[,.(w_high,w_low)])
}
