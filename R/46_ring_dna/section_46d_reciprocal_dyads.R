# 46_ring_dna/section_46d_reciprocal_dyads.R
# Which mm10 CpGs are also present and uniquely aligned in mm9?
# Unit: a complete two-base CpG dyad before requiring public coverage.
# Inputs: original UCSC mm9 autosomes and lengths, UCSC chains, 01b sites.
# Outputs: 46_ring_dna/maps/chr*.rds, tables/mm9_checks.tsv, mm9_sites.tsv,
# reciprocal_lift.tsv and gu_alignment.tsv.
# Working directory: research/R
# Rscript 46_ring_dna/section_46d_reciprocal_dyads.R

suppressPackageStartupMessages(library(rtracklayer))
source("shared/measurements.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"downloads/ring_dna/geo/mm9.chromFa.tar.gz")
size_path <- Sys.getenv("MM9_SIZES","/home/ubuntu/cutruntools/assemblies/chrom.mm9/mm9.chrom.sizes")
ref <- file.path(work,"reference_data")
tables <- "46_ring_dna/tables"
maps <- "46_ring_dna/maps"
dir.create(maps,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
chromosomes <- paste0("chr",1:19)
sizes <- read.delim(size_path,header=FALSE)
length9 <- setNames(sizes$V2,sizes$V1)
to9 <- import.chain(file.path(ref,"mm10ToMm9.over.chain"))
to10 <- import.chain(file.path(ref,"mm9ToMm10.over.chain"))

# 1. Decode the nineteen chromosome FASTAs in one pass over the archive.
# Keep each final base across blocks to recognize CpGs split at a boundary.
receipt <- data.frame(file=basename(archive),size=file.size(archive),md5_expected=unname(tools::md5sum(archive)),
                      sha256=digest::digest(file=archive,algo="sha256"))
print(receipt)
data.table::fwrite(receipt,file.path(tables,"mm9_checks.tsv"),sep="\t")
mm9_positions <- function(path) {
  members <- paste0(chromosomes,".fa")
  con <- pipe(paste("tar -xOzf",shQuote(path),paste(members,collapse=" ")),"r")
  on.exit(close(con))
  current <- NULL
  coord <- list()
  complete <- 0L
  offset <- 0L
  prior <- ""
  repeat {
    lines <- readLines(con,n=150000L,warn=FALSE)
    if (!length(lines)) break
    headers <- which(startsWith(lines,">"))
    blocks <- split(lines,cumsum(seq_along(lines) %in% headers))
    for (block in blocks) {
      if (startsWith(block[1],">")) {
        if (!is.null(current)) stopifnot(offset==length9[current])
        if (!is.null(current)) cat(current,offset,"bases read\n")
        current <- sub(" .*","",substring(block[1],2L))
        stopifnot(current %in% chromosomes,!current %in% names(coord))
        complete <- complete+1L
        block <- block[-1]
        offset <- 0L
        prior <- ""
      }
      if (!length(block)) next
      bases <- toupper(paste0(block,collapse=""))
      sequence <- Biostrings::DNAString(paste0(prior,bases))
      hit <- Biostrings::matchPattern("CG",sequence,fixed=TRUE)
      location <- start(hit)-1L+offset-nchar(prior)
      coord[[current]] <- c(coord[[current]],as.integer(location))
      offset <- offset+nchar(bases)
      prior <- substr(bases,nchar(bases),nchar(bases))
      stopifnot(nchar(prior)==1L)
    }
  }
  stopifnot(complete==length(chromosomes),offset==length9[current],setequal(names(coord),chromosomes))
  coord
}
mm9 <- mm9_positions(archive)
counts <- data.frame(chrom=names(mm9),length=unname(length9[names(mm9)]),cgs=lengths(mm9))
print(counts)
data.table::fwrite(counts,file.path(tables,"mm9_sites.tsv"),sep="\t")

# 2. Mapping a single C could align a window where the second base has
# changed. Require the whole dyad in both directions on the same chromosome
# and the original plus orientation after a round trip.
map_chromosome <- function(chr) {
  grid <- read_sites(chr)
  target <- grid$pos[grid$common]
  query <- GRanges(chr,IRanges(target+1L,width=2L),strand="+")
  lifted <- liftOver(query,to9)
  one <- which(lengths(lifted)==1L)
  candidate <- unlist(lifted[one],use.names=FALSE)
  on_chr <- which(width(candidate)==2L & as.character(seqnames(candidate))==chr)
  mapped <- candidate[on_chr]
  input <- one[on_chr]
  reverse <- liftOver(mapped,to10)
  single <- which(lengths(reverse)==1L)
  back <- unlist(reverse[single],use.names=FALSE)
  exact <- single[width(back)==2L & as.character(seqnames(back))==chr &
                   start(back)==target[input[single]]+1L & as.character(strand(back))=="+"]
  reciprocal <- data.frame(mm10=target[input[exact]],mm9=start(mapped[exact])-1L,
                           strand=as.character(strand(mapped[exact])))
  stopifnot(!anyDuplicated(reciprocal$mm10),!anyDuplicated(reciprocal$mm9),
            all(reciprocal$mm9>=0 & reciprocal$mm9+2L<=length9[chr]))

  # 3. A reciprocal interval is not necessarily a CG in the older
  # assembly. A missing index therefore means no usable mm10 counterpart.
  source <- mm9[[chr]]
  j <- match(reciprocal$mm9,source)
  keep <- !is.na(j)
  index <- rep(NA_integer_,length(source))
  index[j[keep]] <- input[exact[keep]]
  stopifnot(all(target[index[j[keep]]]==reciprocal$mm10[keep]))
  result <- list(mm10=target,mm9=source,index=index,reciprocal=reciprocal)
  saveRDS(result,file.path(maps,paste0(chr,".rds")))
  cat(chr,length(target),"common,",nrow(reciprocal),"reciprocal,",sum(keep),"preserved\n")
  list(lift=data.frame(chr,common=length(target),unique=length(one),syntenic=length(on_chr),
             reciprocal=nrow(reciprocal),minus=sum(reciprocal$strand=="-")),
       sites=data.frame(chrom=chr,reference_mm9=length(source),evoC_common=length(target),
             reciprocal=nrow(reciprocal),preserved=sum(keep),not_cg=sum(!keep),
             reverse=sum(keep & reciprocal$strand=="-")))
}
quantities <- parallel::mclapply(chromosomes,map_chromosome,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(quantities,is.list,TRUE))
if (length(failed)) stop(chromosomes[failed[1]]," ",quantities[[failed[1]]])
sites <- do.call(rbind,lapply(quantities,"[[","sites"))
print(colSums(sites[-1]))
data.table::fwrite(sites,file.path(tables,"gu_alignment.tsv"),sep="\t")
data.table::fwrite(do.call(rbind,lapply(quantities,"[[","lift")),file.path(tables,"reciprocal_lift.tsv"),sep="\t")
cat("Saved ordered maps in",maps,"\n")
