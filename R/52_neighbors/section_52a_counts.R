# 52_neighbors/section_52a_counts.R
# Can two nearby CpGs be compared with separate denominators and
# comparable sequence environments? Unit: a unique mm10 CpG in 51j.
# Inputs: 01 common-site fractions and integer counts, 04a major
# chromosomes, 51j paired sites. Outputs: 52_neighbors/counts/chr*.rds
# and tables/sites_with_counts.tsv. Working directory: research/R
# Rscript 52_neighbors/section_52a_counts.R

source("51_dyads/positions.R")
source("shared/precision.R")
folder <- "52_neighbors/counts"
tables <- "52_neighbors/tables"
for (p in c(folder,tables)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
reference <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
genome <- read.delim("04_reference/tables/sequence.tsv")
source_index <- read.delim("51_dyads/tables/conditional_inputs.tsv")
fields <- c("num_mC","num_hmC","num_modC","num_C","num_total")
data.table::setDTthreads(1L)
stopifnot(file.exists(reference),file.exists(paste0(reference,".fai")))
hash <- function(path) digest::digest(file=path,algo="sha256")
program <- hash("52_neighbors/section_52a_counts.R")

# 1. Count GC bases, CpGs and ambiguous bases from 50 bp before
# the C through 50 bp after the G. At the two adjacent nucleotides,
# encode A,C,G,T as 0,1,2,3 and take the smaller of the forward
# and reverse-complement codes. Preserve a missing context as -1.
context <- function(chr,pos) {
  n <- genome$length[match(chr,genome$chrom)]
  range <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n))
  dna <- Rsamtools::scanFa(Rsamtools::FaFile(reference),param=range)[[1]]
  bases <- charToRaw(as.character(dna))
  at <- pos+1L
  stopifnot(length(bases)==n,min(pos)>=51,max(pos)+52<=n,
            all(bases[at]==charToRaw("C")),all(bases[at+1L]==charToRaw("G")))
  alphabet <- rep(-1L,256)
  alphabet[as.integer(charToRaw("ACGT"))+1L] <- 0:3
  letters <- function(i) alphabet[as.integer(bases[i])+1L]
  left <- letters(at-1L)
  right <- letters(at+2L)
  code <- pmin(4L*left+right,4L*(3L-right)+3L-left)
  code[left<0 | right<0] <- -1L
  gc <- cg <- ambig <- integer(length(pos))
  for (offset in -50:51) {
    b <- letters(at+offset)
    gc <- gc+(b==1L | b==2L)
    if (offset<51) cg <- cg+(b==1L & letters(at+offset+1L)==2L)
    ambig <- ambig+(b<0L)
  }
  stopifnot(min(gc)>=2,min(cg)>=1)
  list(context=code,gc=gc,cg=cg,ambig=ambig)
}

# 2. Collapse duplicate site occurrences only for retrieving counts.
# The chromosome-local window records restore each occurrence in 52b.
positions <- function(chr) {
  info <- source_index[source_index$chrom==chr,]
  queries <- lapply(seq_len(nrow(info)),function(i) {
    file <- file.path("51_dyads/matches",paste0(info$panel[i],"_",chr,"_",info$window[i],".rds"))
    stopifnot(hash(file)==info$sha256[i])
    readRDS(file)$dyad
  })
  sort(unique(unlist(queries,use.names=FALSE)),method="radix")
}
# Load the genomic libraries only when the full comparison is needed.
first <- positions("chr19")
print(head(first))
print(as.data.frame(context("chr19",head(first))))

# 3. Preserve the total modified calls, including unresolved types.
# Confirm older rounded fractions for both P12 sexes and for adult
# batch 2. Batch 1 has documented differences between releases.
attach_counts <- function(chr) {
  pos <- positions(chr)
  x <- read_sites(chr)
  ix <- match(pos,x$pos)
  stopifnot(!anyNA(ix),all(x$common[ix]))
  old <- x$milli[ix,,,drop=FALSE]
  input <- file.path("01_measurements/counts",c("P12","adult"),paste0(chr,".rds"))
  counts <- array(0L,c(length(pos),16L,5L),dimnames=list(NULL,pools$sample_id,fields))
  for (stage in 1:2) {
    samples <- (1:8)+8L*(stage-1L)
    z <- readRDS(input[stage])
    stopifnot(identical(dimnames(z)[[2]],pools$sample_id[samples]),
              identical(dimnames(z)[[3]],fields),dim(z)[1]==length(x$pos))
    counts[,samples,] <- z[ix,,,drop=FALSE]
  }
  depth <- counts[,,3]+counts[,,4]
  stopifnot(all(depth[,1:8]>0))
  supported <- rowSums(depth>0)==16L
  verified <- c(1:8,10,12,14,16)
  for (j in 1:2) {
    error <- abs(1000*counts[,verified,j]/depth[,verified]-old[,verified,j])
    stopifnot(max(error)<.501)
  }
  local <- c(list(pos=pos),context(chr,pos),list(counts=counts))
  file <- file.path(folder,paste0(chr,".rds"))
  saveRDS(local,file)
  stopifnot(identical(local,readRDS(file)))
  cat(chr,length(pos),"dyads,",sum(!supported),"missing in newer counts\n")
  data.frame(chrom=chr,positions=length(pos),lost=sum(!supported),min5=sum(rowSums(depth>=5)==16),
             sha256=hash(file),P12=hash(input[1]),adult=hash(input[2]),code=program)
}
inputs <- parallel::mclapply(autosomes,attach_counts,mc.cores=workers,mc.preschedule=FALSE)
fail <- which(!vapply(inputs,is.data.frame,TRUE))
if (length(fail)) stop(autosomes[fail[1]]," ",inputs[[fail[1]]])
records <- do.call(rbind,inputs)
print(colSums(records[c("positions","lost","min5")]))
write_precise(records,file.path(tables,"sites_with_counts.tsv"))
cat("Saved counts and sequence summaries in",folder,"\n")
