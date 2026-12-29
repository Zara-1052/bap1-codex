# 45_acquisition/tile_measurements.R
# One region for each occupied 500 bp tile. Retain the first base of
# every CpG and the number of sites assigning the regional label.
source("shared/dyad_counts.R")

# All operations refer to the current chromosome, with half-open endpoints.
tile_geometry <- function(start, count, chromosome, dyads, mask, sequence) {
  tiles <- data.frame(chrom=chromosome,start=start,end=start+500L,n=count)
  stopifnot(all(tiles$end <= length(sequence)))
  invisible_cg <- !visible_dyads(mask,dyads$pos)
  tiles$masked_cg <- tabulate(rep(seq_along(count),count)[invisible_cg],nbins=length(count))
  tiles$visible <- visibility_counts(mask,tiles$start,tiles$end)
  sequence_views <- Biostrings::Views(sequence,start=tiles$start+1L,end=tiles$end)
  bases <- Biostrings::letterFrequency(sequence_views,c("G","C","N"))
  tiles$gc <- bases[,"G"] + bases[,"C"]
  tiles$nN <- bases[,"N"]
  tiles$nref <- site_bounds(dyads$reference,tiles$start,tiles$end)$n
  stopifnot(all(tiles$nref >= count))
  tiles
}
# Number of overlapping intervals is the number started minus the number
# ended. This test also handles overlapping peaks within a mark.
touches <- function(start,end,features) {
  findInterval(end-1L,sort(features$start)) > findInterval(start,sort(features$end))
}
tile_overlaps <- function(tiles,exclusions,peaks,chrom_length) {
  chr <- tiles$chrom[1]
  a <- tiles$start
  b <- tiles$end
  for (name in names(exclusions)) {
    x <- exclusions[[name]]
    v <- x[x$chrom==chr, ]
    tiles[[name]] <- touches(a,b,v)
    tiles[[paste0(name,"_wide")]] <- touches(a-1750L,b+1750L,v)
  }
  tiles$clean <- !tiles$cre & !tiles$artifact & !tiles$gaps & tiles$nN == 0L
  tiles$wide <- tiles$clean & !tiles$cre_wide & !tiles$artifact_wide & !tiles$gaps_wide &
                a>=1750L & b+1750L<=chrom_length
  for (name in names(peaks)) {
    x <- peaks[[name]]
    v <- x[x$chrom==chr & x$clean, ]
    tested <- touches(a,b,v)
    gain <- touches(a,b,v[v$direction=="gain", ])
    loss <- touches(a,b,v[v$direction=="loss", ])
    other <- touches(a,b,v[v$direction=="other", ])
    stopifnot(all((gain | loss | other) == tested))
    tiles[[paste0(name,"_tested")]] <- tested
    tiles[[paste0(name,"_gain")]] <- gain
    tiles[[paste0(name,"_loss")]] <- loss
  }
  tiles
}

# Label each site from two control-only segmentations. The tile is mixed
# unless one state covers strictly more than half of its common sites.
tile_states <- function(tiles,pos,regions) {
  groups <- rep(seq_len(nrow(tiles)),tiles$n)
  inside <- function(source, cutoff) {
    x <- regions[regions$source==source & regions$cut==cutoff & regions$eligible, ]
    stopifnot(nrow(x)>0, all(head(x$end,-1) <= tail(x$start,-1)))
    flag <- touches(pos,pos+1L,x)
    stopifnot(sum(flag)==sum(site_bounds(pos,x$start,x$end)$n))
    flag
  }
  for (cut in c(30,50)) {
    p12 <- lapply(paste0("P12_",1:2),inside,cutoff=cut)
    adult <- lapply(paste0("adult_",1:2),inside,cutoff=cut)
    for (e in 1:2) for (a in 1:2) {
      code <- paste0(e,a)
      state <- as.integer(p12[[e]]) + 2L*adult[[a]]
      sizes <- vapply(0:3,function(k) tabulate(groups[state==k],nbins=nrow(tiles)),integer(nrow(tiles)))
      stopifnot(all(rowSums(sizes) == tiles$n))
      dominant <- max.col(sizes, ties.method="first")
      majority <- 2 * sizes[cbind(seq_len(nrow(tiles)),dominant)] > tiles$n
      tiles[[paste0("s",cut,"_",code)]] <- ifelse(majority,dominant - 1L,4L)
      if (cut==30) {
        tiles[[paste0("n_early_",code)]] <- sizes[,2]
        tiles[[paste0("n_adult_",code)]] <- sizes[,3]
      }
    }
  }
  tiles
}

# Each CpG has one vote in the primary estimate. The read-weighted
# alternative is the ratio of summed modified and classified read counts.
tile_percent <- function(dyads,count) {
  key <- rep(seq_along(count),count)
  summed <- function(x) rowsum(x,key,reorder=FALSE)
  depth <- summed(dyads$depth)
  total <- summed(dyads$counts$total)
  stopifnot(all(colSums(depth)==colSums(dyads$depth)),all(colSums(total)==colSums(dyads$counts$total)))
  high <- rowSums(dyads$depth < 5L) == 0L
  values <- list(n5=tabulate(key[high],nbins=length(count)))
  for (mark in names(dyads$counts)) {
    percent <- 100 * dyads$counts[[mark]] / dyads$depth
    means <- summed(percent) / count
    stopifnot(max(abs(colSums(means * count) - colSums(percent))) < 1e-5)
    for (j in 1:16) values[[paste0(mark,j-1L)]] <- float32(means[,j])
  }
  for (j in 1:16) {
    values[[paste0("cov",j-1L)]] <- depth[,j]
    values[[paste0("pooled",j-1L)]] <- float32(100 * total[,j] / depth[,j])
  }
  as.data.frame(values)
}
