# 29_sides/section_29s17_pilot_non_cg.R
# Do pilot EM-seq and WGBS agree after matching the observed positions and excluding shared animals?
# Unit    one covered base per pilot mouse or one common position across mice in a 29w01 window
# Inputs  66d2 reconstructed HDF5 positions, contexts, values and counts, 29w01 regions, mm10
# Outputs 29_sides/tables/noncg/ pilot chromosome measurements and quality counts
# From research/R in mariner_env run
# Rscript 29_sides/section_29s17_pilot_non_cg.R

library(data.table)
setDTthreads(1L)
source("29_sides/non_cg_windows.R")
out <- ch_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
windows <- ch_windows()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
methods <- c("emseq","wgbs")
independent <- c("ctrl_3139","mut_3391")
k36 <- fread("29_k36/tables/k36_metadata.tsv")
mouse_tag <- as.integer(sub("^.*_","",pilot_mice))
stopifnot(identical(pilot_mice[!mouse_tag %in% k36$tag],independent))

# 29s17.1  Extract positions inside the merged intervals once per mouse ----
# The independent sample choice is made by donor identity. Only
# observed positions can enter. The chemistry-specific decoder and
# recovery of chr10–19 WGBS measurements are in 66d2.
pilot_readout <- function(chr,track,span,sequence) {
  y <- read_pilot_sites(chr,track)
  info <- fread(file.path("66_noncg/sites",chr,paste0(track,"_counts.tsv")))
  stopifnot(length(y$p)==info$n_obs,length(y$p)==length(y$v),length(y$p)==length(y$c),
            !is.unsorted(y$p,strictly=TRUE))
  index <- site_bounds(y$p,span$start,span$end)
  i <- rep.int(index$left,index$n)+base::sequence(index$n)
  positions <- y$p[i]
  code <- y$c[i]
  values <- y$v[i]
  probe <- floor(seq(1,length(i),length.out=31L))
  direct <- direct_context(sequence,positions[probe])
  stopifnot(all(direct==code[probe]),all(is.finite(values)),min(values)>=0,max(values)<=1)
  list(position=positions,code=code,rate=values)
}

# 29s17.2  Construct the intersection before aggregating within each window ----
# Begin at the least-covered track. Keep an exact position only if
# every requested mouse contributes the same genomic context there.
shared_pilot <- function(items) {
  counts <- vapply(items,function(x)length(x$position),1L)
  pos <- items[[which.min(counts)]]$position
  for (x in items) {
    i <- findInterval(pos,x$position)
    pos <- pos[i>0L & x$position[pmax.int(i,1L)]==pos]
  }
  code <- NULL
  rates <- list()
  for (mouse in names(items)) {
    y <- items[[mouse]]
    i <- findInterval(pos,y$position)
    stopifnot(all(i>0L),identical(y$position[i],pos))
    if (is.null(code)) code <- y$code[i]
    stopifnot(identical(code,y$code[i]))
    rates[[mouse]] <- y$rate[i]
  }
  list(position=pos,code=code,values=do.call(cbind,rates))
}

# 29s17.3  Keep separate denominators for all, common and independent ----
pilot_intervals <- function(chr) {
  x <- windows[chrom==chr]
  span <- occupied_windows(x)
  sequence <- Rsamtools::scanFa(genome,GenomicRanges::GRanges(chr,IRanges::IRanges(1L,bp[[chr]])))[[1L]]
  results <- list()
  for (method in methods) {
    items <- list()
    for (mouse in pilot_mice) {
      y <- pilot_readout(chr,paste(method,mouse,sep="_"),span,sequence)
      items[[mouse]] <- y
      v <- matrix(y$rate,ncol=1L,dimnames=list(NULL,mouse))
      results[[length(results)+1L]] <- context_sums(x,y$position,y$code,v,paste0(method,"_all"))
    }
    for (subset in c("common","independent")) {
      chosen <- if (subset=="common") pilot_mice else independent
      matched <- shared_pilot(items[chosen])
      results[[length(results)+1L]] <- context_sums(x,matched$position,matched$code,
                                          matched$values,paste(method,subset,sep="_"))
    }
  }
  values <- do.call(cbind,c(list(x),lapply(results,"[[","observations")))
  stopifnot(!anyDuplicated(names(values)),!anyNA(values))
  saveRDS(values,file.path(out,paste0("pilot_",chr,".rds")))
  qc <- rbindlist(lapply(results,"[[","qc"))
  print(qc[kind %in% paste0(methods,"_independent")])
  qc
}
qc <- parallel::mclapply(autos,pilot_intervals,mc.cores=workers)
bad <- which(!vapply(qc,is.data.table,TRUE))
if (length(bad)) stop(autos[bad[1L]]," ",qc[[bad[1L]]])
write_precise(rbindlist(qc),file.path(out,"side_noncg_pilot_qc.tsv"))
cat("Saved pilot measurements in",out,"\n")
