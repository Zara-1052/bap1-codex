# 45_acquisition/section_45q_direct_counts.R
# How much of the age comparison depends on the original fraction grid?
# Unit: 500 bp tile with at least one common, positive-depth raw CpG.
# Inputs: 16 Tabix count exports and sample names from 01a.
# Outputs: 45_acquisition/direct/chr*.bin, tables/direct_sources.tsv.
# Working directory: research/R
# Rscript 45_acquisition/section_45q_direct_counts.R

source("shared/age_effects.R")
source("shared/formats.R")
tables <- "45_acquisition/tables"
direct <- "45_acquisition/direct"
dir.create(direct,recursive=TRUE,showWarnings=FALSE)
tabix <- Sys.getenv("TABIX","/data2/codex/work/environments/mariner_env/bin/tabix")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
pools <- dna_pools()
files <- file.path(repos,ifelse(pools$stage=="P12","bigwig/quant_CG","quant_CG_adult"),
                   paste0(pools$sample_id,".genome.modc_quant.tsv.gz"))
data.table::setDTthreads(1L)

# 1. Use the quantification exports directly. A site does not need to
# appear in the older BigWig grid, but it must have a nonzero denominator
# in all pools. Keep total modification separate from typed mc and hmc.
read_calls <- function(file,chromosome) {
  x <- data.table::fread(cmd=paste(shQuote(tabix),shQuote(file),chromosome),sep="\t",
    header=FALSE,col.names=c("chrom","pos","modified","mc","hmc","unmodified","total","strand"))
  stopifnot(all(x$chrom==chromosome & x$strand=="."),all(x$pos>0),all(diff(x$pos)>0),
    all(x$mc>=0 & x$hmc>=0 & x$unmodified>=0),all(x$mc+x$hmc<=x$modified),
    all(x$modified+x$unmodified<=x$total))
  denominator <- x$modified+x$unmodified
  i <- which(denominator>0)
  list(pos=x$pos[i]-1L,rate=100*cbind(total=x$modified[i],mc=x$mc[i],hmc=x$hmc[i])/denominator[i])
}

# 2. Store the independently recomputed values in the same fixed-width
# layout. A tile has two int32 labels and 48 float32 means in sample order.
encode_windows <- function(start,n,means) {
  key <- writeBin(as.integer(rbind(start,n)),raw(),size=4L,endian="little")
  values <- writeBin(as.numeric(t(means)),raw(),size=4L,endian="little")
  as.raw(rbind(matrix(key,nrow=8),matrix(values,nrow=192)))
}
direct_recount <- function(chromosome) {
  chr <- paste0("chr",chromosome)
  measurements <- lapply(files,read_calls,chromosome=chromosome)
  common <- Reduce(intersect,lapply(measurements,"[[","pos"))
  stopifnot(!is.unsorted(common),!anyDuplicated(common))
  occupied <- rle(common %/% 500L)
  n <- occupied$lengths
  start <- occupied$values*500L
  index <- rep(seq_along(start),n)
  average <- lapply(measurements,function(pool) {
    i <- match(common,pool$pos)
    stopifnot(!anyNA(i))
    rowsum(pool$rate[i,,drop=FALSE],index,reorder=FALSE)/n
  })
  path <- file.path(direct,paste0(chr,".bin"))
  writeBin(encode_windows(start,n,do.call(cbind,average)),path)
  stopifnot(file.size(path)==200*length(start))
  cat(chr,length(common),"positive-depth CpGs in",length(n),"occupied windows\n")
  data.frame(sha256=digest::digest(file=path,algo="sha256"),chrom=chr,bytes=file.size(path),
             sites=length(common),bins=length(n),n5=sum(n>=5L))
}
output <- parallel::mclapply(19:1,direct_recount,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(output,is.data.frame,TRUE))
if (length(failed)) stop(output[[failed[1]]])
sources <- do.call(rbind,output)
print(colSums(sources[c("sites","bins","n5")]))
data.table::fwrite(sources,file.path(tables,"direct_sources.tsv"),sep="\t")
cat("Direct raw intersection saved in",direct,"\n")
