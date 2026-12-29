# 29_me1_design/section_29md17_browser_loci.R
# Which coordinate ranges and transcripts are shown in the three S5D browser panels?
# Unit    one coding exon, drawn shape or signed plotted segment in a locus
# Inputs  29md05 page objects and line segments, 29c01 RefSeq BED and 29c04 historical labels
# Outputs 29_me1_design/tables/ figure_D paths, intervals, genomic positions, coding exon alignments and step-size diagnostics
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md17_browser_loci.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/page_geometry.R")
out <- page_root
objects <- figure_objects()
paths <- readRDS(file.path(out,"figure_line_segments.rds"))
ref <- fread("29_coding/tables/h3k27me1_examples.tsv",dec=".")
bed_path <- fread("29_coding/tables/h3k27me1_sources.tsv")[label=="curated",path]
bed <- fread(bed_path,header=FALSE,dec=".",col.names=c("chrom","start","end","transcript","score",
            "strand","coding_left","coding_right","color","count","widths","starts"))
genes <- c("Reck","Plxnb1","Elovl2")
colors <- c("255,165,0"="me1","255,99,71"="adult","67,110,238"="ub","50,205,50"="ac")

# 29md17.1  Decode the three scale bars and the 24 traced paths ----
# The control path occupies the upper track of the pair.
# Record every signed line segment, including the polygon closure.
page <- objects[y0>410]
page[,locus:=ifelse(x0<190,"Reck",ifelse(x0<350,"Plxnb1","Elovl2"))]
bars <- page[edge=="35,31,32"]
traces <- page[fill %in% names(colors)]
traces[,assay:=unname(colors[fill])]
setorder(traces,locus,assay,y1)
traces[,condition:=c("ctrl","mut"),by=.(locus,assay)]
stopifnot(nrow(traces)==24L,nrow(bars)==3L,all(bars$height<.01),!anyDuplicated(bars$locus))
details <- summary <- list()
for (i in seq_len(nrow(traces))) {
  row <- traces[i]
  piece <- paths[j==row$j][order(part)]
  stopifnot(nrow(piece)==row$parts,row$parts==row$lines)
  stamp <- row[,.(locus,assay,condition,j)]
  details[[i]] <- cbind(stamp,piece[,.(part,x0,y0,x1,y1)])
  width <- abs(piece$x1-piece$x0)
  horizontal <- abs(piece$y1-piece$y0)<.002
  above <- piece$y0<row$y1-.01 & horizontal & width>.002
  scale <- bars[locus==row$locus,width]
  summary[[i]] <- cbind(stamp,segments=nrow(piece),x0=row$x0,x1=row$x1,top=row$y0,bottom=row$y1,
       baseline=row$y1,bar5k=scale,bp_per_point=5000/scale,horizontal=sum(above),
       horiz_sum=sum(width[above]),above_median=median(width[above]),
       vertical=sum(width<.002),slope=sum(width>=.002 & !horizontal))
}
intervals <- rbindlist(summary)
segments <- rbindlist(details)
write_precise(intervals,file.path(out,"figure_D_intervals.tsv"))
write_precise(segments,file.path(out,"figure_D_paths.tsv.gz"))

# 29md17.2  Use coding exons alone to register each panel ----
# The longest transcript need not be the one drawn. Clip
# every exon to its CDS, keeping the original exon index.
numbers <- function(x)as.integer(strsplit(x,",",fixed=TRUE)[[1L]])
exons <- list()
for (gene in genes) {
  p <- ref[symbol==gene][1L]
  candidates <- bed[chrom==p$chrom & start<p$end & end>p$start & startsWith(transcript,"NM_")]
  for (i in seq_len(nrow(candidates))) {
    tx <- candidates[i]
    start <- tx$start+numbers(tx$starts)
    end <- start+numbers(tx$widths)
    stopifnot(start[1L]==tx$start,tail(end,1L)==tx$end,length(start)==tx$count,
          all(head(end,-1L)<=tail(start,-1L)))
    x <- data.table(gene,transcript=tx$transcript,chrom=tx$chrom,strand=tx$strand,exon=seq_along(start)-1L,
       start,end,cds_start=pmax(start,tx$coding_left),cds_end=pmin(end,tx$coding_right))
    x[,center:=(cds_start+cds_end)/2]
    exons[[tx$transcript]] <- x[cds_start<cds_end]
  }
}
annotation <- rbindlist(exons)
print(annotation[,.(exons=.N),by=.(gene,transcript)])

# 29md17.3  Fit to centers then independently check both boundaries ----
# Count agreements within 5 bp for each scale hypothesis.
# Ties use the lowest capped total distance, in the order the
# exon pairs were considered.
align_centers <- function(annotation,shapes,scale) {
  ref <- annotation$center
  x <- shapes$center
  pairs <- combn(seq_along(ref),2L)
  candidates <- list()
  for (k in seq_len(ncol(pairs))) {
    i <- pairs[1L,k]
    j <- pairs[2L,k]
    span <- ref[j]-ref[i]
    if (span<5000) next
    hit <- findInterval(x+span/scale,x,left.open=TRUE)+1L
    for (right in list(hit,hit-1L)) {
      u <- which(right<=length(x) & right>seq_along(x))
      b <- span/(x[right[u]]-x[u])
      use <- which(abs(b/scale-1)<.07)
      if (length(use)) candidates[[length(candidates)+1L]] <- data.table(
             intercept=ref[i]-b[use]*x[u[use]],slope=b[use])
    }
  }
  tests <- rbindlist(candidates)
  estimated <- (matrix(ref,nrow(tests),length(ref),byrow=TRUE)-tests$intercept)/tests$slope
  right <- pmin(findInterval(as.vector(estimated),x,left.open=TRUE)+1L,length(x))
  left <- pmax(right-1L,1L)
  choice <- ifelse(abs(x[right]-estimated)<abs(x[left]-estimated),right,left)
  errors <- abs(matrix(x[choice],nrow(tests))-estimated)*tests$slope
  best <- order(-rowSums(errors<5),rowSums(pmin(errors,5)),method="radix")[1L]
  used <- errors[best,]<5
  ids <- choice[best,]
  stopifnot(sum(used)>=4L,!anyDuplicated(ids[used]))
  chosen <- shapes[ids]
  np <- reticulate::import("numpy",convert=FALSE)
  # NumPy supplies the original scaled least-squares arithmetic
  # at the sub-base boundary. Check against a separate linear fit.
  ab <- array_from_file(np$polyfit(chosen$center[used],ref[used],1L))
  slope <- ab[1L]
  intercept <- ab[2L]
  check <- lm.fit(cbind(1,chosen$center[used]),ref[used])$coefficients
  stopifnot(max(abs(check-rev(ab)))<1e-5)
  y <- copy(annotation)
  y[,shape:=chosen$j]
  y[,position:=intercept+slope*chosen$center]
  y[,left_error:=intercept+slope*chosen$x0-cds_start]
  y[,right_error:=intercept+slope*chosen$x1-cds_end]
  y[,center_error:=position-center]
  y[,used:=used]
  err <- as.matrix(y[which(used),.(left_error,right_error)])
  fit <- data.table(slope,intercept,scale_bar=scale,exon_count=nrow(y),shapes=nrow(shapes),
       matched=sum(used),tested=nrow(tests),center_max=max(abs(y$center_error[used])),
       max_end_error=max(abs(err)),rms_ends=sqrt(mean(err^2)))
  list(summary=fit,details=y)
}
models <- alignments <- list()
for (name in genes) {
  panel <- intervals[locus==name]
  shapes <- objects[between(y0,538,549) & between(height,3,4) & fill=="0,0,0" &
                    between(x,min(panel$x0),max(panel$x1)),.(j,x0,x1,center=x)][order(x0)]
  stopifnot(nrow(panel)==8L,uniqueN(panel$bar5k)==1L,nrow(shapes)>4L,!anyDuplicated(shapes$x0))
  for (tx in sort(unique(annotation[gene==name,transcript]))) {
    rows <- annotation[gene==name & transcript==tx]
    result <- align_centers(rows,shapes,panel$bp_per_point[1L])
    fit <- result$summary
    models[[tx]] <- cbind(gene=name,transcript=tx,chrom=rows$chrom[1L],fit,
                    left=fit$intercept+fit$slope*min(panel$x0),right=fit$intercept+fit$slope*max(panel$x1))
    alignments[[tx]] <- result$details
  }
}
coverage <- rbindlist(models)
print(coverage)
write_precise(coverage,file.path(out,"figure_D_genomic_positions.tsv"))
write_precise(rbindlist(alignments),file.path(out,"figure_D_exons.tsv"))

# 29md17.4  Project each signed horizontal direction, preserving both displays ----
# The first diagnostic counted only positive steps and omitted
# paths drawn in reverse. Measure absolute short steps as well.
chosen <- unique(coverage[order(-matched,rms_ends)],by="gene")
projected <- list()
for (i in seq_len(nrow(chosen))) {
  fit <- chosen[i]
  part <- segments[locus==fit$gene]
  part[,genomic_x0:=fit$intercept+fit$slope*x0]
  part[,genomic_x1:=fit$intercept+fit$slope*x1]
  projected[[i]] <- part
}
projected <- rbindlist(projected)
steps <- projected[,{
  delta <- genomic_x1-genomic_x0
  positive <- delta[delta>0 & delta<200]
  full <- abs(delta[abs(delta)>0 & abs(delta)<200])
  statistics <- rbindlist(lapply(list(positive_only=positive,absolute=full),function(x)
       data.table(n=length(x),prob=c(0,.1,.5,.9,1),bp=as.numeric(quantile(x,c(0,.1,.5,.9,1))))),idcol="rule")
  cbind(forward=sum(delta>0),reverse=sum(delta<0),statistics)
},by=.(locus,assay,condition)]
write_precise(steps,file.path(out,"path_steps.tsv"))
write_precise(projected,file.path(out,"figure_D_projected.tsv.gz"))
cat("Saved",nrow(projected),"projected line segments in",out,"\n")
