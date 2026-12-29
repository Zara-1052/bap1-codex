# 29_sides/section_29s16_combined_non_cg.R
# Which non-CG contexts can be measured at the same positions in pooled control and mutant tracks?
# Unit    one observed base on either strand of a local or paired-side interval
# Inputs  29w01 regions, 66l1 combined BigWig metadata, two original nonCG tracks and mm10 FASTA
# Outputs 29_sides/tables/noncg/ combined chromosome measurements, input probes and quality counts
# From research/R in mariner_env run
# Rscript 29_sides/section_29s16_combined_non_cg.R

library(data.table)
setDTthreads(1L)
source("29_sides/non_cg_windows.R")
out <- ch_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"new/noncg-combined")
manifest <- fread("66_noncg/tables/combined_inputs.tsv")
files <- file.path(root,basename(manifest$path))
names(files) <- c("ctrl","mut")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
windows <- ch_windows()
stopifnot(identical(basename(files),paste0("nonCG_",names(files),".bw")),all(file.size(files)==manifest$size))
print(windows[,.N,by=.(region,side)])

# 29s16.1  Read only the union of the requested sites ----
# Restrict to finite measurements in both tracks. The group-average
# tracks supply one observation per genotype, without mouse-level
# replication. Zero is observed and remains in the denominator.
combined_intervals <- function(chr) {
  pybw <- reticulate::import("pyBigWig",convert=FALSE)
  np <- reticulate::import("numpy",convert=FALSE)
  x <- windows[chrom==chr]
  spans <- occupied_windows(x)
  size <- bp[[chr]]
  sequence <- Rsamtools::scanFa(genome,GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size)))[[1L]]
  reference <- padded_reference(sequence)
  tracks <- lapply(files,pybw$open)
  on.exit(invisible(lapply(tracks,function(track)track$close())))
  for (j in seq_along(tracks)) {
    header <- reticulate::py_to_r(tracks[[j]]$header())
    stopifnot(reticulate::py_to_r(tracks[[j]]$chroms(chr))==size,header$nBasesCovered==manifest$n_covered[j])
  }
  pieces <- probes <- list()
  for (i in seq_len(nrow(spans))) {
    left <- as.integer(spans$start[i])
    right <- as.integer(spans$end[i])
    values <- lapply(tracks,function(track)array_from_file(track$values(chr,left,right,numpy=TRUE)))
    keep <- which(is.finite(values$ctrl) & is.finite(values$mut))
    if (!length(keep)) next
    position <- keep+left-1L
    code <- context_at(reference,position)
    pieces[[i]] <- data.table(position,code,ctrl=values$ctrl[keep],mut=values$mut[keep])

    # 29s16.2  Check the first, middle and last position literally ----
    # Require agreement of the strand-oriented mm10 triplet and
    # the interval containing that single base in each track.
    j <- c(1L,length(position),length(position)%/%2L+1L)
    point <- position[j]
    reference_code <- direct_context(sequence,point)
    stopifnot(all(code[j]==reference_code))
    for (id in names(tracks)) {
      for (k in j) {
        p <- as.integer(position[k])
        interval <- tracks[[id]]$intervals(chr,p,p+1L)
        z <- array_from_file(np$asarray(interval,dtype="float64"))
        stopifnot(nrow(z)==1L,z[1L,1L]<=p,z[1L,2L]>p,z[1L,3L]==values[[id]][keep[k]])
      }
    }
    probes[[i]] <- pieces[[i]][j]
  }

  # 29s16.3  Assign the same cytosine to all overlapping comparisons ----
  observations <- rbindlist(pieces)
  result <- context_sums(x,observations$position,observations$code,
            as.matrix(observations[,.(ctrl,mut)]),"combined")
  print(result$qc)
  saveRDS(cbind(x,result$observations),file.path(out,paste0("combined_",chr,".rds")))
  write_precise(rbindlist(probes),file.path(out,paste0("combined_checks_",chr,".tsv.gz")))
  result$qc
}
qc <- parallel::mclapply(autos,combined_intervals,mc.cores=workers)
bad <- which(!vapply(qc,is.data.table,TRUE))
if (length(bad)) stop(autos[bad[1L]]," ",qc[[bad[1L]]])
write_precise(rbindlist(qc),file.path(out,"side_noncg_combined_qc.tsv"))
cat("Saved combined measurements in",out,"\n")
