# 29_me1_design/browser_profiles.R
# Match a graphical trace against BigWig run midpoints without
# fitting its horizontal scale to a chromatin measurement.
source("29_marker_signals/proxy_tracks.R")
design_root <- "29_me1_design/tables"
browser_loci <- function() {
  d <- as.data.table(tsv_decimal(file.path(design_root,"figure_D_genomic_positions.tsv")))
  chosen <- unique(d[order(-matched,rms_ends)],by="gene")
  stopifnot(nrow(chosen)==3L,all(chosen$matched==chosen$shapes),max(chosen$max_end_error)<2)
  chosen[,start:=as.integer(floor(left/50)*50)]
  chosen[,end:=as.integer(ceiling(right/50)*50)]
  chosen
}
# A closed trace can return to its baseline. At a shared
# coordinate the largest upward displacement gives its height.
trace_profile <- function(paths,place,group,mark) {
  z <- paths[locus==place & condition==group & assay==mark][order(part)]
  stopifnot(nrow(z)>0L)
  y <- c(z$y0,z$y1)
  x <- c(z$genomic_x0,z$genomic_x1)
  v <- data.table(x=x,y=max(y)-y)
  v[,.(y=max(y)),by=x][order(x)]
}
track_runs <- function(values,start) {
  first <- c(1L,which(diff(values)!=0)+1L)
  left <- start[first]
  right <- c(tail(left,-1L),tail(start,1L)+50L)
  list(values=values,mid=(left+right)/2,height=values[first])
}
# Integrate no extra bins around the query. Keep original
# endpoints for every native run touching a 50 bp sample.
native_runs <- function(track,chrom,start) {
  x <- read_bigwig(track,chrom,start[1L],tail(start,1L)+50L)
  stopifnot(all(tail(x$start,-1L)==head(x$end,-1L)),all(x$start%%50L==0L & x$end%%50L==0L),
            x$start[1L]<=start[1L],tail(x$end,1L)>=tail(start,1L)+50L)
  list(values=x$value[findInterval(start,x$end)+1L],mid=(x$start+x$end)/2,height=x$value)
}
# Exclude the 500 bp margins, then use native midpoint matches
# within three bases. Resolve ties toward the left-hand run.
match_vertices <- function(trace,source,left,right) {
  points <- source$mid
  height <- source$height
  inside <- points>left & points<right & height>0
  view <- trace[x>left & x<right & y>.01]
  stopifnot(nrow(view)>0)
  after <- pmin(findInterval(view$x,points,left.open=TRUE)+1L,length(points))
  before <- pmax(1L,after-1L)
  ids <- ifelse(abs(view$x-points[after])<abs(view$x-points[before]),after,before)
  distance <- abs(view$x-points[ids])
  use <- distance<=3 & height[ids]>0
  selected <- ids[use]
  measured <- height[selected]
  plotted <- view$y[use]
  score <- slope <- error <- NA_real_
  if (length(measured)>2 && min(diff(range(measured)),diff(range(plotted)))>0) {
    slope <- sum(measured*plotted)/sum(measured^2)
    score <- cor(measured,plotted)
    error <- max(abs(plotted-slope*measured))
  }
  data.table(vertices=nrow(view),source_runs=sum(inside),match=sum(use),unique_runs=uniqueN(selected),
      fraction=mean(use),match_r=score,slope_match=slope,absolute_error=error,median_distance=median(distance))
}
profile_shape <- function(target,y) {
  stopifnot(max(target)>0,max(y)>0)
  if (diff(range(y))==0) return(data.table(r=NA_real_,diff_r=NA_real_,slope=NA_real_,rank=NA_real_,relative_rmse=NA_real_))
  factor <- sum(target*y)/sum(y^2)
  data.table(r=cor(target,y),diff_r=cor(diff(target),diff(y)),slope=factor,
            rank=cor(target,y,method="spearman"),relative_rmse=sqrt(sum((target-factor*y)^2)/sum(target^2)))
}
