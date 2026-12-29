# 47_progression/section_47b_normal_signal.R
# How strongly are regulatory sites and gene bodies marked in normal granule cells?
# Unit: a base-weighted signal per interval in each of six GSE339012 files.
# Inputs: 47a grid queries, 19c long gene means, local nuclear BigWigs.
# Outputs: 47_progression/tables/reference_signal.rds, reference_signal.tsv.gz,
# reference_sources.tsv and grid_probes.tsv.
# Working directory: research/R
# Rscript 47_progression/section_47b_normal_signal.R

source("shared/measurements.R")
source("shared/precision.R")
tables <- "47_progression/tables"
tracks <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/nuclear")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
labels <- c(d14="H3K27ac_IVEd14_ctrl",d8="H3K27ac_IVEd8_ctrl",d4="H3K27ac_IVEd4_ctrl",
            wt_brd="P22_Brd4_WT",etv="H3K27ac_IVEd8_etv1-sg1-2",brd="H3K27ac_IVEd8_brd4-sg1-2")
data.table::setDTthreads(1)
queries <- readRDS(file.path(tables,"grid_queries.rds"))
long <- data.table::fread("19_long_genes/tables/external_signal.tsv.gz",data.table=FALSE)
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)

# 1. These external files use a continuous 50 bp grid. Verify the native
# endpoints before expanding repeated heights. Use direct BigWig means
# on six nonaligned intervals per chromosome as an independent check.
measure <- function(name) {
  path <- file.path(tracks,paste0("GSE339012_",labels[[name]],".bigwig"))
  bw <- rtracklayer::BigWigFile(path)
  decoder <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(decoder$close())
  np <- reticulate::import("numpy",convert=FALSE)
  values <- rep(NA_real_,nrow(queries))
  probes <- list()
  for (chr in unique(queries$chrom)) {
    n <- unname(sizes[chr])
    z <- rtracklayer::import(bw,which=GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n)))
    a <- BiocGenerics::start(z)-1L
    b <- BiocGenerics::end(z)
    stopifnot(all(a==c(0,head(b,-1))),all(a%%50==0),all(b>a),tail(b,1)==n,
              all(is.finite(z$score)),min(z$score)>=0)
    signal <- rep(z$score,ceiling(b/50)-a%/%50L)
    i <- which(queries$chrom==chr)
    values[i] <- signal_mean(signal,queries$start[i],queries$end[i])
    rng <- np$random$default_rng(4518L+as.integer(sub("chr","",chr)))
    left <- as.integer(array_from_file(rng$integers(3200000L,as.integer(n-100000L),6L)))
    right <- left+vapply(seq_along(left),function(j)
      as.integer(reticulate::py_to_r(rng$integers(501L,20089L))),integer(1))
    direct <- vapply(seq_along(left),function(j)
      reticulate::py_to_r(decoder$stats(chr,left[j],right[j],type="mean",exact=TRUE))[[1]],numeric(1))
    average <- signal_mean(signal,left,right)
    stopifnot(all(abs(direct-average)<=2e-5+5e-6*abs(direct)))
    probes[[chr]] <- data.frame(tag=name,chrom=chr,left,right,average,direct)
  }
  stopifnot(all(is.finite(values)),min(values)>= -1e-6)
  earlier <- which(queries$panel=="previous")
  ordered <- earlier[match(long$gid,queries$id[earlier])]
  stopifnot(!anyNA(ordered))
  error <- max(abs(values[ordered]-long[[name]]))
  stopifnot(error<1e-7)
  cat(name,length(values),"intervals. Largest difference from 19c",error,"\n")
  list(signal=values,probes=do.call(rbind,probes),audit=data.frame(tag=name,file=path,
    checksum=digest::digest(file=path,algo="sha256"),length=length(values),matched=length(ordered),
    maximum_error=error))
}

# 2. Keep the complete query panel in RDS. The reference table downstream
# uses the same nine significant digits as the original exchange table.
by_track <- parallel::mclapply(names(labels),measure,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_track,is.list,TRUE))
if (length(bad)) stop(names(labels)[bad[1]]," ",by_track[[bad[1]]])
signals <- data.frame(queries,setNames(lapply(by_track,"[[","signal"),names(labels)))
saveRDS(signals,file.path(tables,"reference_signal.rds"))
write_precise(signals[signals$panel!="previous", ],file.path(tables,"reference_signal.tsv.gz"),digits=9)
write_precise(do.call(rbind,lapply(by_track,"[[","audit")),file.path(tables,"reference_sources.tsv"))
write_precise(do.call(rbind,lapply(by_track,"[[","probes")),file.path(tables,"grid_probes.tsv"))
cat("External measurements in",tables,"\n")
