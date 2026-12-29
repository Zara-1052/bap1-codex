# 63_chromatin_identity/section_63n_random_loci.R
# Do arbitrary autosomal loci show contrasts as large as the apparent Bap1 disagreements?
# Unit    One of 3,000 random core positions per library in ATAC and RING1B.
# Inputs  63a indexed BAMs, chromosome lengths in their headers and the original random stream.
# Outputs 63_chromatin_identity/null/{loci,atac_null,ring1b_null}.tsv.gz.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63n_random_loci.R

suppressPackageStartupMessages(library(Rsamtools))
source("shared/precision.R")
source("shared/formats.R")
libraries <- read.delim("63_chromatin_identity/tables/libraries.tsv")
out <- "63_chromatin_identity/null"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
autosomes <- paste0("chr",1:19)
n_loci <- 3000L
seed <- 20261219L
bams <- subset(libraries,source=="bam" & mark %in% c("ATAC","RING1B"))

# 1. Draw one zero-based position on a concatenated autosome reference.
# The original random number generator accepts totals above 2^31. Keep
# these in double precision when crossing R's signed integer boundary.
lengths <- as.numeric(scanBamHeader(bams$path[1])[[1]]$targets[autosomes])
stopifnot(!anyNA(lengths))
random <- reticulate::import("random",convert=FALSE)$Random(seed)
integer_py <- reticulate::import_builtins(convert=FALSE)$int
genome <- integer_py(sum(lengths))
real_py <- reticulate::import_builtins(convert=FALSE)$float
draws <- vapply(seq_len(n_loci),function(i)
  reticulate::py_to_r(real_py(random$randrange(genome))),0)
offset <- c(0,cumsum(lengths))
index <- findInterval(draws,offset)
local <- draws-offset[index]
# The historical procedure clipped positions within 20 kb of a chromosome
# end. It did not discard the draw or sample a replacement.
positions <- pmax(20000,pmin(local,lengths[index]-20000))
loci <- data.frame(locus=seq_len(n_loci)-1L,chrom=autosomes[index],pos=as.integer(positions))
write_precise(data.frame(loci,draw=draws,original=local),file.path(out,"loci.tsv.gz"))
print(head(loci))
cat(sum(positions!=local),"positions moved away from chromosome ends\n")

# 2. Preserve the Bap1 core and promoter-free flank geometry at each
# random position. One read-one alignment can belong to more than one
# locus. Count it once per distinct (start, span) within each window.
count_null <- function(x,pos) {
  span <- abs(x$isize)
  start <- pmin(x$pos,x$mpos)-1L
  keep <- bitwAnd(x$flag,3844L)==0L & bitwAnd(x$flag,66L)==66L &
          x$mapq>=30L & span>=1L & span<=2000L
  mid <- start+span%/%2L-pos
  in_core <- mid>=0L & mid<2759L
  in_flank <- (mid>=-10632L & mid< -5032L) | (mid>=3368L & mid<13368L)
  # Integer key encoded without rounding at mm10 chromosome lengths.
  distinct <- !duplicated(as.numeric(start[keep])*2001+span[keep])
  c(core=sum(in_core[keep][distinct]),flankB=sum(in_flank[keep][distinct]))
}
read_loci <- function(row) {
  header <- as.numeric(scanBamHeader(row$path)[[1]]$targets[autosomes])
  if (!identical(header,lengths)) stop("Target lengths in ",row$library)
  measured <- matrix(NA_real_,nrow=nrow(loci),ncol=2L)
  for (chr in autosomes) {
    i <- which(loci$chrom==chr)
    i <- i[order(loci$pos[i])]
    if (!length(i)) next
    p <- loci$pos[i]
    # Convert the padded half-open interval to a 1-based closed query.
    windows <- GenomicRanges::GRanges(chr,IRanges::IRanges(p-10632L-2000L+1L,p+13368L+2000L))
    param <- ScanBamParam(which=windows,what=c("pos","mpos","flag","mapq","isize"))
    data <- scanBam(row$path,param=param)
    stopifnot(length(data)==length(p))
    measured[i,] <- t(vapply(seq_along(i),function(j) count_null(data[[j]],p[j]),numeric(2)))
  }
  stopifnot(!anyNA(measured))
  cat(row$library,sum(measured[,1]),"core fragments,",sum(measured[,2]),"flank fragments\n")
  data.frame(loci,library=row$library,core=measured[,1],flankB=measured[,2])
}

# 3. Inspect a single library before extending the count to both panels.
atac_one <- read_loci(bams[1,])
print(head(atac_one))
other <- parallel::mclapply(2:nrow(bams),function(i) read_loci(bams[i,]),mc.cores=workers,
                             mc.preschedule=FALSE)
bad <- which(!vapply(other,is.data.frame,TRUE))
if (length(bad)) stop(bams$library[bad[1]+1L]," ",other[[bad[1]]])
measures <- rbind(atac_one,do.call(rbind,other))
for (mark in c("ATAC","RING1B")) {
  ids <- bams$library[bams$mark==mark]
  panel <- measures[measures$library %in% ids,]
  panel <- panel[order(panel$locus,match(panel$library,ids)),]
  stopifnot(nrow(panel)==n_loci*length(ids),!anyDuplicated(panel[c("library","locus")]))
  write_precise(panel,file.path(out,paste0(tolower(mark),"_null.tsv.gz")))
  cat(nrow(panel),mark,"rows saved in",out,"\n")
}
