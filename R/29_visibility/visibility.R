# 29_visibility/visibility.R
# Summits and quiet controls differ by one base in width. Use the
# original half-open bounds and select the right central base in
# an even-width window.
source("27_esc/window_features.R")
source("shared/precision.R")
visibility_root <- "29_visibility/tables"
visibility_fields <- c("mask401","mask1001","fraction","fraction_sq","clear_mid","clear_max",
                       "interruptions","usable180","usable350")
visibility_mask <- "27_esc/tables/regions/hidden"
visible_runs <- function(bad) {
  boundary <- which(diff(c(FALSE,!bad,FALSE))!=0L)
  first <- boundary[seq_along(boundary)%%2L==1L]
  after <- boundary[seq_along(boundary)%%2L==0L]
  width <- after-first
  center <- length(bad)%/%2L+1L
  spans <- first<=center & after>center
  stopifnot(sum(width)==sum(!bad),sum(spans)==as.integer(!bad[center]))
  c(mid=sum(width[spans]),longest=max(0L,width),runs=length(width))
}
# A fragment is readable here when both 101-base mates avoid all
# extra hard masking. Interior bases between the mates can be masked.
visible_midpoints <- function(bad,left,width,span) {
  cumulative <- c(0L,cumsum(bad))
  start <- left+seq_len(width)-1L-(span-1L)%/%2L
  second <- start+span-101L
  absent <- function(index)cumulative[index+101L+1L]-cumulative[index+1L]
  clear <- absent(start)+absent(second)==0L
  probe <- width%/%3L+1L
  positions <- c(start[probe],second[probe])
  stopifnot(clear[probe]==!any(bad[c(positions[1L]+1:101,positions[2L]+1:101)]))
  sum(clear)
}
# Read each original chromosome mask once. Its disjoint run
# boundaries toggle a base from visible to hidden and back.
window_visibility <- function(x) {
  sizes <- fread("04_reference/tables/sequence.tsv")
  width <- unique(x$end-x$start)
  margin <- 200L
  stopifnot(length(width)==1L,all(x$start>=margin),
     all(x$end+margin<=sizes$length[match(x$chrom,sizes$chrom)]))
  by_chrom <- lapply(unique(x$chrom),function(chr) {
    i <- which(x$chrom==chr)
    mask <- readRDS(file.path(visibility_mask,paste0(chr,".rds")))
    edges <- as.integer(rbind(mask$start,mask$end))
    stopifnot(!is.unsorted(edges),all(diff(edges)>0L))
    hidden <- hidden_bases(mask,x$start[i],x$end[i])
    counts <- t(vapply(x$start[i],function(left) {
      position <- left-margin-1L+seq_len(width+2L*margin)
      bad <- findInterval(position,edges)%%2L==1L
      measured <- bad[margin+seq_len(width)]
      midpoint <- margin+width%/%2L+1L
      c(m401=sum(bad[midpoint+(-200:200)]),m1001=sum(bad[midpoint+(-500:500)]),
        masked=sum(measured),visible_runs(measured),
        u180=visible_midpoints(bad,margin,width,180L),u350=visible_midpoints(bad,margin,width,350L))
    },numeric(8L)))
    if (!all(counts[,"masked"]==hidden)) {
      j <- which(counts[,"masked"]!=hidden)[1L]
      stop("Coverage disagrees at ",chr," ",x$start[i[j]])
    }
    cbind(data.table(row=i),as.data.table(counts))
  })
  raw <- rbindlist(by_chrom)[order(row)]
  stopifnot(all(raw$row==seq_len(nrow(x))))
  score <- raw[,.(mask401=m401/401,mask1001=m1001/1001,fraction=masked/width,
        fraction_sq=(masked/width)^2,clear_mid=mid/width,clear_max=longest/width,
        interruptions=runs,usable180=u180/width,usable350=u350/width)]
  list(raw=raw[,!"row"],score=score)
}
