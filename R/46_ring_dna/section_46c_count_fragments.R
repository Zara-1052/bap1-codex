# 46_ring_dna/section_46c_count_fragments.R
# Does local chromatin signal survive counting only high-quality unique fragments?
# Unit: a retained paired-end library at a RING1B or H2AK119ub summit,
# and in every autosomal 250 bp bin for the disjoint analysis in chapter 45.
# Inputs: 46a summits, 46b fragment file manifest.
# Outputs: 46_ring_dna/counts/<sample>.rds, grids/<sample>/chr*.rds,
# tables/fragment_counts.tsv and direct_checks.tsv.gz.
# Working directory: research/R
# Rscript 46_ring_dna/section_46c_count_fragments.R

source("46_ring_dna/count_midpoints.R")
tables <- "46_ring_dna/tables"
grids <- "46_ring_dna/grids"
counts <- "46_ring_dna/counts"
for (path in c(grids,counts)) dir.create(path,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
libraries <- read.delim(file.path(tables,"library_sources.tsv"),na.strings="NA")
summits <- readRDS(file.path(tables,"peaks.rds"))
chromosomes <- paste0("chr",1:19)
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[chromosomes]
methods <- c("proper","q30","unique","short","nucleosomal","long")

# 1. Locate a site in both coordinate systems. A summit window has odd
# width and can straddle tile boundaries. The grid needs different counts.
example <- summits[1,c("panel","row","chrom","center")]
print(transform(example, first=center-200L, last=center+200L, bin=center%/%250L))

# 2. Preserve the original library ordering and every primary and extra
# sample. Duplicate endpoints are resolved independently within a library.
count_library <- function(j) {
  library <- libraries[j, ]
  cat(library$sample, library$mark, "reading",library$file,"\n")
  root <- file.path(grids,library$sample)
  dir.create(root,showWarnings=FALSE)
  hash <- digest::digest(file=library$file,algo="sha256",serialize=FALSE)
  fragments <- read_parquet(library$file,c("ch","left","span","mapq"))
  stopifnot(!is.unsorted(fragments$ch),min(fragments$ch)==1L,max(fragments$ch)==19L)
  boundary <- c(0L,findInterval(1:19,fragments$ch))
  depth <- setNames(numeric(6),methods)
  observed <- probes <- list()
  seed <- if (library$mark %in% c("ring","ring_extra")) 24689L else 3172L
  for (k in 1:19) {
    chr <- chromosomes[k]
    at <- which(summits$chrom==chr)
    span <- (boundary[k]+1L):boundary[k+1L]
    f <- fragments[span, ]
    result <- count_midpoints(f,summits$center[at],sizes[k],seed+k)
    saveRDS(result$grid,file.path(root,paste0(chr,".rds")))
    depth <- depth + result$depth
    observed[[k]] <- data.frame(index=at,result$summits)
    probes[[k]] <- data.frame(sample=library$sample,chrom=chr,result$probe)
  }
  stopifnot(depth["proper"]==nrow(fragments),depth["q30"]==sum(fragments$mapq>=30L),
            depth["unique"]==sum(depth[c("short","nucleosomal","long")]))
  joined <- do.call(rbind,observed)
  joined <- joined[order(joined$index), ]
  stopifnot(identical(joined$index,seq_len(nrow(summits))))
  regions <- data.frame(summits[c("panel","row","chrom","center")],joined[-1],row.names=NULL)
  saveRDS(regions,file.path(counts,paste0(library$sample,".rds")))
  totals <- data.frame(library,source=hash,as.list(depth))
  data.table::fwrite(totals,file.path(counts,paste0(library$sample,".tsv")),sep="\t",na="NA")
  cat(library$sample,"counts",depth,"\n")
  list(summary=totals,probes=do.call(rbind,probes))
}

# 3. Process libraries one at a time per worker to keep whole fragments
# in memory for only the active files. No genotype is pooled at this step.
recounts <- parallel::mclapply(seq_len(nrow(libraries)),count_library,mc.cores=workers,mc.preschedule=FALSE)
failure <- which(!vapply(recounts,is.list,TRUE))
if (length(failure)) stop(libraries$sample[failure[1]]," ",recounts[[failure[1]]])
totals <- dplyr::bind_rows(lapply(recounts,"[[","summary"))
probes <- dplyr::bind_rows(lapply(recounts,"[[","probes"))
data.table::fwrite(totals,file.path(tables,"fragment_counts.tsv"),sep="\t",na="NA")
data.table::fwrite(probes,file.path(tables,"direct_checks.tsv.gz"),sep="\t",na="NA")
print(aggregate(totals[methods],list(mark=totals$mark),sum))
cat("Saved",nrow(totals),"libraries in",counts,"and",grids,"\n")
