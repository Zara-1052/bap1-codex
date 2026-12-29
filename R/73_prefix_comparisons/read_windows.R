# 73_prefix_comparisons/read_windows.R
# Shared panels for event, strand and dyad analyses. All coordinates
# refer to the plus-strand C, even for a read on the minus strand.
source("72_tet_changes/gene_groups.R")
prefix_tables <- "73_prefix_comparisons/tables"
prefix_labels <- c("tkOx","tkBs","wtOx","wtBs")
prefix_data <- function(assay) readRDS(file.path("69_strand_index/annotated",paste0(assay,".rds")))
prefix_membership <- function(assay) readRDS(file.path(prefix_tables,paste0(assay,"_members.rds")))
prefix_windows <- function() readRDS(file.path(prefix_tables,"windows.rds"))

# Keep the row number from 71c. One anchor creates three BED intervals
# and the two flanks will share one count. The center is included.
anchor_windows <- function(elements,panels,tags,core=200L,gap=500L,outer=2000L) {
  stopifnot(all(tags %in% names(panels)),0L<core,core<=gap,gap<outer)
  group <- function(name) {
    i <- which(panels[[name]])
    h <- elements[i, ]
    window <- function(label,left,right) data.frame(group=name,window=label,id=i-1L,
          chrom=h$chrom,start=h$center+left,end=h$center+right)
    rbind(window("core",-core,core+1L),window("flank",-outer,-gap),
          window("flank",gap+1L,outer+1L))
  }
  do.call(rbind,lapply(tags,group))
}
body_windows <- function(genes,groups,tags=names(groups)) {
  stopifnot(all(tags %in% names(groups)))
  do.call(rbind,lapply(tags,function(name) {
    i <- which(groups[[name]])
    data.frame(group=name,window="gene",id=genes$id[i],genes[i,c("chrom","start","end")],row.names=NULL)
  }))
}

# A group is the union of its intervals. Counting the number of
# starts and ends at or before a base handles nested or repeated
# intervals. A hit on two flanks contributes only once. A hit on a
# core and a flank belongs to the core. Begin afresh for each group.
event_membership <- function(pos,windows) {
  answer <- list()
  for (name in sort(unique(windows$group),method="radix")) {
    panel <- windows[windows$group==name, ]
    taken <- rep(FALSE,length(pos))
    for (win in sort(unique(panel$window),method="radix")) {
      d <- panel[panel$window==win, ]
      depth <- findInterval(pos,sort(d$start))-findInterval(pos,sort(d$end))
      if (any(depth<0L)) stop("Negative depth at ",pos[which(depth<0L)[1]])
      hit <- which(depth>0L & !taken)
      key <- paste(name,win)
      answer[[key]] <- list(group=name,window=win,index=hit,
                           repeated=sum(depth>1L),prior_core=sum(taken & depth>0L))
      taken[hit] <- TRUE
    }
  }
  answer
}
# Include ties at the lower end of a bin. Density is the number
# of *reference* dyads in [C-100,C+101), including this dyad.
density_band <- function(pos,reference,breaks=c(3L,6L,10L)) {
  count <- findInterval(pos+100L,reference)-findInterval(pos-101L,reference)
  stopifnot(all(count>0))
  findInterval(count,breaks)
}
fraction_band <- function(y) findInterval(y,c(.15,.50,.85))

# Preserve the chronological order in 69i within a chromosome.
# Window membership is independent of read direction, cycle and Q.
prefix_index <- function(assay,windows) {
  data <- prefix_data(assay)
  indices <- split(seq_len(nrow(data)),data$chr)
  blocks <- list()
  records <- list()
  for (i in seq_along(chromosomes)) {
    chrom <- chromosomes[i]
    j <- indices[[as.character(i)]]
    local <- windows[windows$chrom==chrom, ]
    hits <- event_membership(data$pos[j],local)
    for (hit in hits) {
      key <- paste(chrom,hit$group,hit$window)
      blocks[[key]] <- j[hit$index]
      records[[key]] <- data.frame(assay,chrom,group=hit$group,window=hit$window,
                         n=length(hit$index),repeated=hit$repeated,prior_core=hit$prior_core)
    }
  }
  list(lookup=do.call(rbind,records),events=blocks)
}
