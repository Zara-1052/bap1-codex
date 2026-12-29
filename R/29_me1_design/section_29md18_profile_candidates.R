# 29_me1_design/section_29md18_profile_candidates.R
# Do the displayed browser traces resemble a single library, a mean of libraries, or measured fragment coverage?
# Unit    a 50 bp grid position and each native BigWig or fragment run around three loci
# Inputs  29md17 coding-exon coordinates, 29c12 me1 template sources and 02a individual BigWigs
# Outputs 29_me1_design/tables/ figure_D profile matrices and per-track agreement statistics
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md18_profile_candidates.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/browser_profiles.R")
out <- design_root
loci <- browser_loci()
# The emitted page positions passed through a shortest-decimal
# export. Feed that same representation to the source reader.
paths <- as.data.table(reparse_decimal(fread(file.path(out,"figure_D_projected.tsv.gz"),dec=".")))
s <- fread("29_coding/tables/coding_me1_libraries.tsv")
marks <- c(me1="k27me1",adult="me3",ac="ac",ub="ub")
stopifnot(all(fingerprint(s$path)==s$sha256))

# 29md18.1  Count every me1 template touching a 50 bp window ----
# These profiles use the full outer span and the original
# two filter definitions. Their counts differ from a single
# midpoint per template used in the gene-level tests.
fragment_runs <- function(locus,start) {
  profiles <- list()
  for (i in seq_len(nrow(s))) {
    d <- one_chromosome(s$path[i],locus$chrom)
    for (mode in c("all","map30")) {
      use <- if (mode=="all") seq_len(nrow(d)) else which(d$mapq>=30L)
      first <- sort.int(d$left[use],method="radix")
      last <- sort.int(d$left[use]+d$span[use],method="radix")
      counts <- findInterval(start+50,first,left.open=TRUE)-findInterval(start,last)
      stopifnot(min(counts)>=0)
      name <- paste(mode,s$condition[i],s$rep[i],sep="_")
      profiles[[name]] <- c(track_runs(counts,start),group=s$condition[i],type=mode)
    }
  }
  profiles
}

# 29md18.2  Compare equal-shape combinations without adjusting location ----
# For averaged profiles first rescale each source to unit root
# mean square. These are shape comparisons, with no estimate of
# absolute per-cell abundance. Keep the two me1 dates separate.
candidate_averages <- function(profiles,group,start) {
  all <- profiles
  for (kind in c("file","all","map30")) {
    selected <- profiles[vapply(profiles,function(z)z$type==kind & z$group==group,TRUE)]
    if (length(selected)<2L) next
    x <- do.call(cbind,lapply(selected,"[[","values"))
    sizes <- sqrt(colMeans(x^2))
    stopifnot(min(sizes)>0)
    normalized <- sweep(x,2L,sizes,"/")
    sets <- list(average=seq_len(ncol(x)))
    if (kind!="file") sets <- c(sets,list(P63=1:2,P78=3:4))
    for (label in names(sets)) {
      y <- rowMeans(normalized[,sets[[label]],drop=FALSE])
      id <- paste(kind,label,sep="_")
      all[[id]] <- c(track_runs(y,start),group=group,type=id)
    }
  }
  all
}

# 29md18.3  Measure native vertex support independently of profile correlation ----
# A trace can track a broad domain yet miss individual run
# boundaries. Compute the two metrics on the same interior.
scores <- profiles <- list()
for (i in seq_len(nrow(loci))) {
  locus <- loci[i]
  start <- seq(locus$start,locus$end-1L,by=50L)
  positions <- start+25L
  left <- locus$left+500
  right <- locus$right-500
  use <- positions>left & positions<right
  raw <- fragment_runs(locus,start)
  for (label in names(marks)) {
    sheet <- histone_key[mark==marks[[label]] & stage=="adult"]
    stopifnot(nrow(sheet)>0,all(file.size(sheet$path)==sheet$size))
    candidates <- list()
    for (j in seq_len(nrow(sheet))) {
      v <- native_runs(sheet$path[j],locus$chrom,start)
      candidates[[sheet$track[j]]] <- c(v,group=sheet$condition[j],type="file")
    }
    if (label=="me1") candidates <- c(candidates,raw)
    for (group in c("ctrl","mut")) {
      trace <- trace_profile(paths,locus$gene,group,label)
      target <- approx(trace$x,trace$y,xout=positions,yleft=0,yright=0)$y
      sources <- candidate_averages(candidates,group,start)
      frame <- data.table(gene=locus$gene,chrom=locus$chrom,mark=label,condition=group,start,used=use,profile=target)
      for (name in names(sources)) {
        x <- sources[[name]]
        agreement <- match_vertices(trace,x,left,right)
        shape <- profile_shape(target[use],x$values[use])
        scores[[length(scores)+1L]] <- cbind(gene=locus$gene,mark=label,displayed=group,reference=x$group,
              source=name,source_type=x$type,n_bins=sum(use),agreement,shape)
        frame[,(name):=as.numeric(x$values)]
      }
      profiles[[length(profiles)+1L]] <- frame
    }
  }
  cat(locus$gene,length(start),"grid positions\n")
}
table <- rbindlist(scores)
stopifnot(!anyDuplicated(table,by=c("gene","mark","displayed","source")))
best <- unique(table[order(-fraction,-r)],by=c("gene","mark","displayed"))
print(best[mark=="me1",.(gene,displayed,source,vertices,match,r)])
write_precise(table,file.path(out,"figure_D_sources.tsv"))
write_precise(rbindlist(profiles,fill=TRUE),file.path(out,"figure_D_profiles.tsv.gz"))
cat("Saved",nrow(table),"browser comparisons in",out,"\n")
