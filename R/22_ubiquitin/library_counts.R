# 22_ubiquitin/library_counts.R
# Compute midpoint counts on the O1 partition. Unlike the independent
# recount in 20d, the O1 analysis uses the RIGHT central base when a
# fragment has even length. All interval ends remain excluded.

# A code only stores several categorical columns together. It has no
# ordinal interpretation. Return a named list of per-chromosome arrays.
bin_codes <- function(chr,path) {
  x <- readRDS(file.path(path,paste0(chr,".rds")))
  extra <- readRDS(file.path(path,paste0(chr,"_extra.rds")))
  pc <- readRDS(file.path(path,paste0(chr,"_pc.rds")))
  list(cell = x$lab * 4L + x$ovl,
       segment = x$segment,
       adult = (x$lab*6L + pc$adult+1L)*6L + pc$dist,
       P13 = (x$lab*6L + pc$P13+1L)*6L + pc$dist,
       main = x$lab + 8L*(x$ovl + 4L*(extra$dac + 12L*(extra$tierN + 6L*extra$tierT))),
       flank = x$lab2k + 8L*x$lab20k,
       fullx = x$full + 8L*x$lab)
}
scheme_sizes <- c(main=8L*4L*12L*6L*6L,flank=64L,fullx=64L)

# Read only one library at a time. The P12 and RING1B lab BAM measurements
# include both the minimum mate quality and read-1 quality in the new 20b
# files. Reproduce this analysis's read-1 rule and original positive-TLEN
# error independently of the two-mate fragment study.
library_fragments <- function(meta,work,pair_dir) {
  retained <- file.path(work,"retained")
  if (meta$input == "lab_bam") {
    if (nzchar(pair_dir)) {
      path <- file.path(pair_dir,paste0(meta$library,".parquet"))
      d <- as.data.table(read_parquet(path,c("ch","left","span","q1","tlen_pos")))
      setnames(d,"q1","mapq")
      d <- d[span>0 & span<65535L]
    } else {
      path <- file.path(retained,"opus/fragments",paste0(meta$name,".parquet"))
      d <- as.data.table(read_parquet(path))
    }
  } else {
    branch <- switch(meta$input,public="fragments",public_me3="opus/fragments_me3_adult",
                     remapped="masking/fragments")
    path <- file.path(retained,branch,paste0(meta$srr,".parquet"))
    d <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  }
  stopifnot(all(d$ch %in% 1:19),all(d$span > 0),all(d$left >= 0))
  if (!is.integer(d$left)) d[,left:=as.integer(left)]
  setorder(d,ch,left,span,mapq)
  d
}

# Quality is filtered before collapse. The last member of each sorted
# endpoint group therefore represents its highest quality. Polarity
# remains relevant only for reconstructing the initial half-pair branch.
quality_filters <- function(f,extended=FALSE) {
  repeated <- c(diff(f$left) == 0L & diff(f$span) == 0L,FALSE)
  unique_endpoint <- !repeated
  q30 <- f$mapq >= 30L
  selected <- q30 & unique_endpoint
  groups <- list(q30_dedup=selected,q30_all=q30)
  if (extended) {
    groups$q1_dedup <- f$mapq >= 1L & unique_endpoint
    groups$q42_dedup <- f$mapq >= 42L & unique_endpoint
    groups$q30_dedup_lt150 <- selected & f$span < 150L
    groups$q30_dedup_150to300 <- selected & f$span >= 150L & f$span <= 300L
    groups$q30_dedup_gt300 <- selected & f$span > 300L
  }
  groups
}

# Assign each fragment only to the nearest control ATAC interval center.
# Break equidistant ties to the left. The archive uses open distance edges
# at ±3,000 bases and half-open length bins [0,120), [120,250), [250,2000).
# Also quantify the alternate 250-base boundary suggested by the prose.
summit_profile <- function(midpoint,span,centers) {
  k <- findInterval(midpoint,centers,left.open=TRUE)
  d_left <- midpoint - centers[pmax(1L,k)]
  d_right <- midpoint - centers[pmin(k+1L,length(centers))]
  signed <- ifelse(abs(d_left)<=abs(d_right),d_left,d_right)
  use <- which(abs(signed)<3000L)
  bin <- (signed[use]+3000L)%/%25L + 1L
  lengths <- span[use]
  part <- findInterval(lengths,c(120L,250L,2000L))
  historical <- tabulate(bin+part*240L,nbins=720L)
  stated <- tabulate(bin+findInterval(lengths,c(120L,251L))*240L,nbins=720L)
  data.table(len=rep(c("sub","mono","long"),each=240L),pos=rep(seq(-2988L,2987L,by=25L),3L),
             historical,stated)
}

# Return the rank/length sensitivity counts using the same midpoint for
# every choice of filter. Chromosome-specific counts remain inspectable.
filter_counts <- function(filters,bin,codes) {
  output <- lapply(names(filters),function(label) {
    indices <- bin[filters[[label]]]
    rbindlist(lapply(names(scheme_sizes),function(scheme) {
      counts <- tabulate(codes[[scheme]][indices]+1L,nbins=scheme_sizes[scheme])
      stopifnot(sum(counts)==length(indices))
      keep <- which(counts>0)
      data.table(variant=label,scheme,code=keep-1L,count=counts[keep])
    }))
  })
  rbindlist(output)
}

# Readable fragment depth refers only to labels 0–6. Retain unreadable
# bins as a row for the check of the historical DiffBind numerator.
summarize_cells <- function(counts,duplicates=FALSE) {
  x <- matrix(counts,nrow=8L,byrow=TRUE)
  prefix <- if (duplicates) "dup_n_" else "n_"
  total <- c(rowSums(x),colSums(x)[2:4])
  setNames(as.list(total),paste0(prefix,c(class_names,"ov_up","ov_down","ov_invariant")))
}

# The output includes all fields needed for book-keeping, interpretation
# and independent checks, plus raw counts at control H3K27ac intervals.
measure_library <- function(fragments,meta,codes,ac,centers,genome_size,version,bin_dir) {
  expanded <- meta$mark=="ub" && meta$stage=="adult"
  temporal <- meta$mark %in% c("ub","ac")
  use_segments <- !meta$mark %in% c("me1","ring1b") && version=="all" && meta$input!="remapped"
  if (version=="historical") fragments <- fragments[tlen_pos==1L]
  indices <- split(seq_len(nrow(fragments)),fragments$ch)
  raw <- nrow(fragments)
  high <- sum(fragments$mapq>=30L)
  by_chrom <- queries <- profiles <- sensitivity <- list()
  aggregated <- list()
  segment_counts <- list()
  summary <- list(n_all=raw,n_q30=high,n_q1=sum(fragments$mapq>=1L),n_q42=sum(fragments$mapq>=42L))
  moved <- moved_class <- 0L

  for (i in seq_along(mouse_autosomes)) {
    chr <- mouse_autosomes[i]
    f <- fragments[indices[[as.character(i)]]]
    max_end <- max(f$left+f$span)
    if (max_end>genome_size[i]) stop("Out of bounds ",meta$library," ",chr)
    summary[[paste0("maxend_frac_ch",i)]] <- round(max_end/genome_size[i],6)
    labels <- codes[[i]]
    n <- length(labels$cell)
    mid <- f$left + f$span%/%2L
    bin <- pmin(mid%/%50L+1L,n)
    filters <- quality_filters(f,expanded)
    selected <- filters$q30_dedup
    b <- bin[selected]
    left_bin <- (f$left[selected]+(f$span[selected]-1L)%/%2L)%/%50L + 1L
    moved <- moved + sum(left_bin!=b)
    moved_class <- moved_class + sum(labels$cell[left_bin]!=labels$cell[b])
    raw_cells <- tabulate(labels$cell[bin[filters$q30_all]]+1L,nbins=32L)
    cells <- tabulate(labels$cell[b]+1L,nbins=32L)
    pc_adult <- tabulate(labels$adult[b]+1L,nbins=288L)
    pc_p13 <- tabulate(labels$P13[b]+1L,nbins=288L)
    by_chrom[[i]] <- list(raw=raw_cells,cells=cells,adult=pc_adult,P13=pc_p13)
    if (use_segments) {
      # Segment codes are globally consecutive in chromosome order.
      # Unreadable bins have code −1 and never enter an analysis segment.
      id <- labels$segment[b]
      first <- min(labels$segment[labels$segment>=0L])
      last <- max(labels$segment)
      segment_counts[[i]] <- tabulate(id[id>=0L] - first+1L,nbins=last-first+1L)
    }
    if (expanded) {
      sensitivity[[i]] <- filter_counts(filters,bin,labels)
      aggregated[[i]] <- vapply(filters,sum,numeric(1))
      if (meta$input=="public") {
        profile <- tabulate(b,nbins=n)
        saveRDS(profile,file.path(bin_dir,paste0(meta$srr,"_",chr,".rds")))
      }
    }
    if (temporal) {
      p <- ac[chrom==chr]
      y <- mid[selected]
      usable <- labels$cell[b]%/%4L < 7L
      peak_count <- function(x) {
        x <- sort.int(as.integer(x),method="radix")
        findInterval(p$end,x,left.open=TRUE)-findInterval(p$start,x,left.open=TRUE)
      }
      queries[[i]] <- data.table(id=p$id,n=peak_count(y),readable=peak_count(y[usable]))
      if (meta$stage=="adult") profiles[[i]] <- summit_profile(y,f$span[selected],centers[[chr]])
    }
  }

  totals <- lapply(names(by_chrom[[1L]]),function(key)Reduce("+",lapply(by_chrom,"[[",key)))
  names(totals) <- names(by_chrom[[1L]])
  depth <- sum(totals$cells[1:28])
  stopifnot(sum(totals$raw)==high, sum(totals$adult)==sum(totals$cells),
            sum(totals$P13)==sum(totals$cells))
  counts <- c(list(n_all=raw,n_q30=high,n_unique=sum(totals$cells),readable_total=depth),
              summarize_cells(totals$cells),summarize_cells(totals$raw,TRUE),
              list(midpoint_bin_changes=moved,midpoint_cell_changes=moved_class))
  if (expanded) {
    variants <- colSums(do.call(rbind,aggregated))
    summary <- c(summary,setNames(as.list(variants),paste0("n_",names(variants))))
  }
  if (use_segments) stopifnot(sum(unlist(segment_counts,use.names=FALSE))==depth)
  list(counts=as.data.table(counts),cells=totals$cells,adult=totals$adult,P13=totals$P13,
       segment_counts=unlist(segment_counts,use.names=FALSE),peaks=rbindlist(queries),
       profile=if (length(profiles)) rbindlist(profiles)[,.(historical=sum(historical),stated=sum(stated)),by=.(len,pos)] else NULL,
       sensitivity=if (expanded) rbindlist(sensitivity)[,.(count=sum(count)),by=.(variant,scheme,code)] else NULL,
       receipt=as.data.table(summary))
}
