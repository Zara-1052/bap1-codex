# 45_acquisition/section_45ab_independent_activity.R
# Can independent chromatin measurements explain a normal DNA trajectory?
# Unit: one 500 bp tile, its 1 kb neighborhood and the outer 3 kb.
# Inputs: 45l positions, GSE339012 BigWigs from 47b, 37 Frank read manifest and endpoints.
# Outputs: 45_acquisition/tables/{zhao_covariates.rds,frank_covariates.rds,independent_probes.tsv}
# Working directory: research/R
# Rscript 45_acquisition/section_45ab_independent_activity.R

suppressPackageStartupMessages(library(data.table))
source("45_acquisition/tile_bands.R")
source("37_nuclear/normal_reads.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
nuclear <- "37_nuclear/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
positions <- panel_positions()
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)
zhao <- read.delim("47_progression/tables/reference_sources.tsv")
frank <- merge(read.delim(file.path(nuclear,"frank_valid_reads.tsv")),
               read.delim(file.path(nuclear,"frank_realignments.tsv")),by="accession")
stopifnot(nrow(frank)==4L,nrow(zhao)==6L,!anyDuplicated(frank$accession),all(frank$sha256==frank$source))

# 1. The normal time points track acetylation in differentiating granule
# cells. Also retain the profiles from Etv1 and Brd4 perturbations. Each
# BigWig supplies a continuous 50 bp grid, as in 47b.
normal_signal <- function(row) {
  path <- row$file
  stopifnot(digest::digest(file=path,algo="sha256")==row$checksum)
  bw <- rtracklayer::BigWigFile(path)
  decoder <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(decoder$close())
  values <- matrix(NA_real_,nrow(positions),3,dimnames=list(NULL,paste("normal",row$tag,bands,sep="_")))
  tests <- list()
  for (chr in unique(positions$chrom)) {
    chrom_size <- sizes[[chr]]
    run <- rtracklayer::import(bw,which=GenomicRanges::GRanges(chr,IRanges::IRanges(1L,chrom_size)))
    a <- BiocGenerics::start(run)-1L
    b <- BiocGenerics::end(run)
    stopifnot(all(a==c(0,head(b,-1))),all(a%%50==0),all(b>a),tail(b,1)==chrom_size,min(run$score)>=0)
    heights <- rep(run$score,ceiling(b/50)-a%/%50)
    i <- which(positions$chrom==chr)
    values[i, ] <- three_bands(heights,positions$center[i])
    selected <- i[length(i)%/%3L+1L]
    center <- as.integer(positions$center[selected])
    direct <- reticulate::py_to_r(decoder$stats(chr,center-500L,center+500L,type="mean",exact=TRUE))[[1]]
    estimate <- values[selected,2]
    stopifnot(abs(direct-estimate)<=2e-5+1e-5*abs(estimate))
    tests[[chr]] <- data.frame(tag=row$tag,chr,center,direct,estimate)
  }
  cat(row$tag,nrow(values),"windows\n")
  list(data=as.data.frame(values),direct=dplyr::bind_rows(tests))
}
signals <- parallel::mclapply(seq_len(nrow(zhao)),function(i) normal_signal(zhao[i, ]),mc.cores=workers)
bad <- which(!vapply(signals,is.list,TRUE))
if (length(bad)) stop(zhao$tag[bad[1]]," ",signals[[bad[1]]])
external <- dplyr::bind_cols(positions,dplyr::bind_cols(lapply(signals,"[[","data")))
saveRDS(external,file.path(tables,"zhao_covariates.rds"))
write_precise(dplyr::bind_rows(lapply(signals,"[[","direct")),file.path(tables,"independent_probes.tsv"))

# 2. Frank supplies single-end reads. Deduplicate MAPQ 30 or higher
# by the oriented 5' endpoint, then shift it 75 bp into the fragment.
# Divide by all in-bounds shifted endpoints in this library.
normal_chip <- function(row) {
  stopifnot(digest::digest(file=row$path,algo="sha256")==row$source)
  reads <- read_parquet(row$path)
  units <- 0
  counts <- matrix(0,nrow(positions),3L,dimnames=list(NULL,paste("Frank",row$age,row$rep,bands,sep="_")))
  for (chromosome in 1:19) {
    chr <- paste0("chr",chromosome)
    ends <- read_endpoints(reads[reads$ch==chromosome, ],sizes[chr])
    shifted <- ends$position[ends$distinct]+75L*ends$step[ends$distinct]
    kept <- sort.int(shifted[shifted>=0 & shifted<sizes[chr]],method="radix")
    units <- units+length(kept)
    i <- which(positions$chrom==chr)
    center <- positions$center[i]
    n <- vapply(c(250L,500L,2000L),function(w) site_bounds(kept,center-w,center+w)$n,integer(length(i)))
    counts[i, ] <- cbind(n[,1],n[,2],n[,3]-n[,2])
  }
  stopifnot(min(counts)>=0,units==row$dedup75)
  cat(row$accession,units,"unique high-quality shifted reads\n")
  as.data.frame(1e6*counts/units)
}
activity <- parallel::mclapply(seq_len(nrow(frank)),function(i) normal_chip(frank[i, ]),mc.cores=workers)
bad <- which(!vapply(activity,is.data.frame,TRUE))
if (length(bad)) stop(frank$accession[bad[1]]," ",activity[[bad[1]]])
normal <- dplyr::bind_cols(positions,dplyr::bind_cols(activity))
saveRDS(normal,file.path(tables,"frank_covariates.rds"))
print(head(normal[,c("chrom","start","Frank_P7_1_near","Frank_P60_1_near")]))
cat("Two independent activity panels in",tables,"\n")
