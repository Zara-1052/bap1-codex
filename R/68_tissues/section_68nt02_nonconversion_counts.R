# 68_tissues/section_68nt02_nonconversion_counts.R
# Which strand and how many nonconverted reads does each frequency represent?
# Unit: a complete mm9 CpG pair, transferred to the mm10 reference grid.
# Inputs: 68nt01 ACE maps, 46d reciprocal coordinates and 53e/f matching contexts.
# Outputs: 68_tissues/ace/*/chr*.rds and tables/ace_{TetTKO.ESC,WT.ESC,WT.Neuron}.tsv.
# Working directory: research/R
# Rscript 68_tissues/section_68nt02_nonconversion_counts.R

source("68_tissues/ace_inputs.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
schema <- c("chr","start","end","freqC","coverage","strand")
sources <- read.delim(file.path(tissue_tables,"ace_sources.tsv"))
context <- read.delim("53_sequence/tables/cross_assembly.tsv")
for (id in ace_names) dir.create(dirname(ace_path("chr1",id)),recursive=TRUE,showWarnings=FALSE)

# 1. Retain only unique reciprocal mappings with the exact flanking
# sequence. A minus orientation interchanges the two observed strands.
paired_positions <- function(chr) {
  reference <- readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))
  lift <- reference$reciprocal
  position <- read_words(chr)$pos
  same <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
  keep <- which(same)
  hit <- match(position[keep],lift$mm10)
  row <- match(lift$mm9[hit],reference$mm9)
  reverse <- lift$strand[hit]=="-"
  check <- context[context$chrom==chr,]
  stopifnot(!anyDuplicated(lift$mm10),!anyDuplicated(lift$mm9),all(diff(lift$mm10)>0),
      !anyNA(hit),!anyNA(row),!anyDuplicated(row),sum(reverse)==check$reverse_match,
      length(keep)==check$match,length(position)==check$n)
  list(ref=reference$mm9,n=length(position),use=keep,row=row,reverse=reverse)
}

# 2. Check every source coordinate and recover the unique integer
# numerator consistent with the six-digit frequency. A row with depth
# zero remains unobserved even when the deposited frequency is zero.
align_ace <- function(chr,id,rows) {
  map <- paired_positions(chr)
  stopifnot(all(rows$chr==chr),nrow(rows)==2*length(map$ref))
  first <- seq(1L,nrow(rows),2L)
  stopifnot(all(rows$end==rows$start+1L),all(rows$strand[first]=="+"),all(rows$strand[first+1L]=="-"),
        identical(rows$start[first],map$ref),all(rows$start[first+1L]==map$ref+1L))
  n <- rows$coverage
  h <- rows$freqC*n
  rounded <- as.integer(round(h))
  error <- abs(h-rounded)
  bad <- which(n<0L | n>=65536L | rows$freqC<0 | rows$freqC>1 |
      (n==0 & rows$freqC!=0) | error>.00000051*n+1e-9 | error>=.5)
  if (length(bad)) {
    print(rows[bad[1],])
    stop("Ambiguous count at ",chr," row ",bad[1])
  }
  stopifnot(all(is.finite(rows$freqC)),!anyNA(n))
  counts <- array(0L,c(map$n,2L,2L),dimnames=list(NULL,c("plus","minus"),ace_fields))
  for (s in 1:2) {
    source_row <- 2L*map$row-ifelse(map$reverse, s-1L,2L-s)
    counts[map$use,s,1] <- rounded[source_row]
    counts[map$use,s,2] <- n[source_row]
  }
  stopifnot(all(counts[,,1]<=counts[,,2]))
  path <- ace_path(chr,id)
  saveRDS(list(source=id,counts=counts),path)
  minimum <- pmin(counts[,1,2],counts[,2,2])
  cat(id,chr,length(first),"paired mm9 sites,",sum(minimum>=5),"with 5+ calls on each strand\n")
  data.frame(chrom=chr,mm9=length(first),covered=sum(n>0),depth=sum(n),C=sum(rounded),
        max_depth=max(n),rounding_error=max(error),exact=length(map$use),reverse=sum(map$reverse),
        paired=sum(minimum>0),paired5=sum(minimum>=5),bytes=file.size(path),
        sha256=digest::digest(file=path,algo="sha256"))
}

# 3. Stream whole chromosomes without sorting the deposited rows.
# The table also contains non-autosomal sequences. Do not assign
# those to the autosomal grid used by the developmental comparison.
read_ace_map <- function(id) {
  file <- ace_file(id)
  path <- file.path(nano_downloads,file)
  stopifnot(digest::digest(file=path,algo="sha256")==sources$sha256[match(file,sources$name)])
  input <- gzfile(path,"rt")
  on.exit(close(input))
  stopifnot(identical(strsplit(readLines(input,1),"\t")[[1]],schema))
  previous <- ""
  seen <- character()
  parts <- out <- list()
  repeat {
    lines <- readLines(input,400000L,warn=FALSE)
    if (!length(lines)) break
    chunk <- data.table::fread(text=paste(lines,collapse="\n"),header=FALSE,
          sep="\t",col.names=schema,colClasses=c(freqC="numeric"),data.table=FALSE)
    blocks <- rle(chunk$chr)
    ends <- cumsum(blocks$lengths)
    for (j in seq_along(ends)) {
      chr <- blocks$values[j]
      if (previous!=chr) {
        if (previous %in% autosomes) out[[previous]] <- align_ace(previous,id,do.call(rbind,parts))
        stopifnot(!chr %in% seen)
        parts <- list()
        seen <- c(seen,chr)
        previous <- chr
      }
      if (chr %in% autosomes) {
        start <- ends[j]-blocks$lengths[j]+1L
        parts[[length(parts)+1L]] <- chunk[start:ends[j],]
      }
    }
  }
  if (previous %in% autosomes) out[[previous]] <- align_ace(previous,id,do.call(rbind,parts))
  stopifnot(setequal(names(out),autosomes))
  print(setdiff(seen,autosomes))
  result <- do.call(rbind,out)
  write_precise(result,file.path(tissue_tables,paste0("ace_",id,".tsv")))
  colSums(result[c("mm9","covered","depth","C","exact","paired5")])
}
summaries <- parallel::mclapply(ace_names,read_ace_map,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(summaries,is.numeric,TRUE))
if (length(bad)) stop(ace_names[bad[1]]," ",summaries[[bad[1]]])
print(do.call(rbind,summaries))
cat("Saved strand and coverage arrays under 68_tissues/ace\n")
