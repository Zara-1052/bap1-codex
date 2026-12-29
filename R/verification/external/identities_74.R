# Rscript verification/external/identities_74.R
# Compact evidence of all positional decisions, independent of the
# published output fields. Hash ordered little-endian 32-bit integers.
# A group assignment and an assay-specific inclusion mask determine
# their intersection, with no additional site filter.
source("74_tet_reads/position_sums.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
out <- "verification/external/identities_74"
dir.create(out,showWarnings=FALSE)
signature <- function(y) digest::digest(writeBin(as.integer(y),raw(),size=4L,endian="little"),
                                        algo="sha256",serialize=FALSE)
capture <- function(chr) {
  groups <- direct_sets(chr)
  windows <- lapply(groups,function(x) data.frame(chrom=chr,group=x$group,window=x$window,
                           n=length(x$index),positions=signature(x$index-1L)))
  profile <- pc_dna(chr)
  state <- reference_channels(profile)$state
  which_bin <- which(is.finite(state))
  bins <- data.frame(chrom=chr,n=length(which_bin),indices=signature(which_bin-1L),bin=signature(state[which_bin]))
  counts <- list()
  for (mode in direct_modes) {
    raw <- channel_counts(chr,mode,length(profile$pos))
    all <- direct_support(raw)
    for (name in names(all)) {
      case <- all[[name]]
      counts[[paste(mode,name)]] <- data.frame(chrom=chr,mode=mode,support=name,n=sum(case$ok),
                    positions=signature(which(case$ok)-1L),
                    totals=signature(case$n),C=signature(case$C))
    }
    rm(case,all,raw)
    invisible(gc())
  }
  cat(chr,length(counts),"support masks and both count arrays\n")
  list(windows=do.call(rbind,windows),strata=bins,counts=do.call(rbind,counts))
}
x <- parallel::mclapply(chromosomes,capture,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(x,is.list,TRUE)))
for (table in names(x[[1]])) {
  data <- do.call(rbind,lapply(x,"[[",table))
  write_precise(data,file.path(out,paste0(table,".tsv")))
}
