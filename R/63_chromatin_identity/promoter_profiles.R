# 63_chromatin_identity/promoter_profiles.R
# Extract zero-based TSS coordinates from the specified GTF feature.
# On chr19 choose genes, on chr11 choose individual transcripts.
identity_starts <- function(gtf) {
  input <- gzfile(gtf,"rt")
  on.exit(close(input))
  selected <- character()
  repeat {
    lines <- readLines(input,n=100000L)
    if (!length(lines)) break
    selected <- c(selected,grep("^chr19\t[^\t]+\tgene\t|^chr11\t[^\t]+\ttranscript\t",lines,value=TRUE))
  }
  fields <- t(vapply(strsplit(selected,"\t",fixed=TRUE),function(x) x[c(1,4,5,7)],character(4)))
  positions <- ifelse(fields[,4]=="+",as.integer(fields[,2])-1L,as.integer(fields[,3])-1L)
  lapply(split(positions,fields[,1]),function(x) sort(unique(x)))
}

# Union before intersecting. The original gene window stops one base
# earlier on its high-coordinate side than the transcript window.
promoter_windows <- function(positions,chrom) {
  left <- pmax(0L,positions-1000L)
  stop <- positions+if (chrom=="chr19") 1000L else 1001L
  IRanges::reduce(IRanges::IRanges(left+1L,stop))
}
near_start <- function(position,promoters) {
  i <- findInterval(position+1L,IRanges::start(promoters))
  i>0L & position+1L<=IRanges::end(promoters)[pmax(i,1L)]
}
chrom_profile <- function(path,library,chrom,promoters,check_lane=FALSE) {
  targets <- Rsamtools::scanBamHeader(path)[[1L]]$targets
  size <- unname(targets[chrom])
  fields <- c("flag","mapq","isize","pos","mpos")
  if (check_lane) fields <- c(fields,"qname")
  x <- scan_interval(path,chrom,0L,size,fields)
  span <- abs(x$isize)
  use <- which(usable_read(x) & bitwAnd(x$flag,66L)==66L & span>=1L & span<=2000L)
  mid <- pmin(x$pos[use],x$mpos[use])-1L+span[use]%/%2L
  if (anyNA(mid) || any(mid<0 | mid>=size)) stop("Invalid midpoint ",library)
  bin <- if (chrom=="chr19") 5000L else 10000L
  counts <- tabulate(mid%/%bin+1L,nbins=size%/%bin+1L)
  lane <- NULL
  if (check_lane) {
    ids <- head(x$qname,100000L)
    labels <- sub("^([^:]+):[^:]+:([^:]+:[^:]+):.*","\\1:\\2",ids)
    lane <- data.frame(library=library,lane=names(table(labels)),reads=as.vector(table(labels)))
  }
  in_promoters <- sum(near_start(mid,promoters))
  stats <- data.frame(library=library,chrom=chrom,n=length(mid),inside=in_promoters,
                      fraction=in_promoters/length(mid))
  cat(library,chrom,length(mid),"fragments,",in_promoters,"near TSS\n")
  list(stats=stats,counts=counts,lane=lane)
}

# Binary64 left-to-right addition follows the original profile mean.
# Preserving equal ranks matters when computing Spearman correlations.
class_centers <- function(profiles,marks,method,excluded=character()) {
  choices <- c("H2AZ","H2AZac","H2AZub")
  ids <- colnames(profiles)
  stopifnot(identical(names(marks),ids))
  do.call(rbind,lapply(ids,function(id) {
    values <- vapply(choices,function(mark) {
      peers <- ids[marks==mark & !ids %in% c(id,excluded)]
      stopifnot(length(peers)>0L)
      center <- Reduce(`+`,lapply(peers,function(name) profiles[,name]))/length(peers)
      cor(profiles[,id],center,method=method)
    },0)
    winner <- choices[which.max(values)]
    names(values) <- paste0(if (method=="spearman") "rho_" else "r_",choices)
    data.frame(library=id,label_mark=marks[id],t(values),best=winner,row.names=NULL)
  }))
}
