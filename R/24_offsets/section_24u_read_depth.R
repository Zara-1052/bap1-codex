# 24_offsets/section_24u_read_depth.R
# Is the reported input height compatible with mapped reads per kilobase
# per million mapped reads (RPKM) in the available BAM?
# Unit is one mapped record and one touched chr19 50 bp bin.
# Inputs are the five RING1B and GST BAMs, 24p plots and their input BigWigs.
# Outputs are tables/depth_check.tsv and depth/ per-bin observations.
# Working directory is research/R
# Rscript 24_offsets/section_24u_read_depth.R

library(data.table)
setDTthreads(1L)
source("24_offsets/height_distributions.R")
root <- "24_offsets/tables"
out <- file.path(root,"depth")
dir.create(out,showWarnings=FALSE)
alignments <- "/data2/rs_256/workdir/aligned.aug10/sorted"
samtools <- Sys.which("samtools")
sets <- fread(file.path(root,"sets.tsv"),colClasses="character")
chr <- "chr19"
size <- readRDS(file.path(root,"mask/chr19.rds"))$length
n <- ceiling(size/50L)
selected <- data.table(
    label=c("ring_ctrl1_idx1","ring_mut1_idx2","ring_mut3_idx6","gst250917_ctrl1","gst250917_mut1"),
    track=c("adult_ring_ctrl_main_1","adult_ring_mut_main_1","adult_ring_mut_main_3",
            "adult_gst_ctrl_250917_1","adult_gst_mut_250917_1"))
chosen <- sets[selected,on="track"]
chosen[,bam:=file.path(alignments,sub("_norm[.]bw$","",basename(base_path)))]
chosen[mark=="gst",bam:=file.path(alignments,sub("^sorted_","",basename(bam)))]
stopifnot(all(file.exists(chosen$bam)),nzchar(samtools))
print(chosen[,.(label,track,bam)])

# 24u.1  Count a read once in each 50 bp bin it touches ----
# Keep both mates and all mapped records. Exclude skipped and deleted
# bases from the reference footprint. Two split blocks within the same
# bin still represent one read. A count can span multiple bins.
read_depth <- function(path,chr,size) {
  query <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  param <- Rsamtools::ScanBamParam(which=query,what=c("pos","cigar"),
                            flag=Rsamtools::scanBamFlag(isUnmappedQuery=FALSE))
  reads <- Rsamtools::scanBam(path,param=param)[[1L]]
  aligned <- GenomicAlignments::cigarRangesAlongReferenceSpace(reads$cigar,pos=reads$pos,
                                                        ops=c("M","=","X"),drop.empty.ranges=TRUE)
  id <- rep.int(seq_along(aligned),lengths(aligned))
  spans <- unlist(aligned,use.names=FALSE)
  # The returned ranges are one-based and closed.
  left <- (IRanges::start(spans)-1L)%/%50L+1L
  right <- (IRanges::end(spans)-1L)%/%50L+1L
  duplicate <- id==shift(id,fill=0L)
  left[duplicate] <- pmax(left[duplicate],shift(right,fill=0L)[duplicate]+1L)
  valid <- right>=left
  total <- ceiling(size/50L)
  counts <- cumsum(tabulate(left[valid],total)-tabulate(right[valid]+1L,total))
  list(reads=length(reads$pos),counts=counts)
}

# 24u.2  Compare the available BAM with both representations of the signal ----
# The original depth calculation anticipated exact RPKM counts, then
# discovered a later proper-pair filter in the available BAM histories.
# Recover the implied normalizing depth from the smallest positive height
# and count how often it gives an integer. The inference assumes that
# the smallest nonzero interval represents one read.
results <- list()
for (i in seq_len(nrow(chosen))) {
  sample <- chosen[i]
  stats <- fread(text=paste(system2(samtools,c("idxstats",shQuote(sample$bam)),stdout=TRUE),collapse="\n"),
                 header=FALSE,col.names=c("chrom","length","mapped","unmapped"))
  mapped <- sum(stats$mapped)
  autosomal <- stats[chrom %in% mouse_autosomes,sum(mapped)]
  depth <- read_depth(sample$bam,chr,size)
  runs <- read_signal_runs(sample$base_path,chr,size)
  x <- expand_signal(runs,n)
  y <- expand_signal(read_signal_runs(sample$path,chr,size),n)
  reported_scale <- mapped/1e6*50/1000
  expected <- x*reported_scale
  inferred_scale <- sum(depth$counts)/sum(x)
  usable <- x>=1
  positive <- runs$height[runs$height>0]
  step <- min(positive)
  implied_depth <- 1e6/(.05*step)
  implied <- round(x/step)
  integer_rate <- mean(abs(positive/step-round(positive/step))<1e-3)
  example <- data.table(start=(seq_len(n)-1L)*50L,observed=depth$counts,
                        base=x,plotted=y,predicted=expected,implied=implied)
  print(example[which.max(abs(observed-predicted))])
  saveRDS(example,file.path(out,paste0(sample$label,".rds")))
  results[[i]] <- data.table(label=sample$label,track=sample$track,bam=sample$bam,
        mapped_reads=mapped,autosomal_mapped=autosomal,chr19_reads=depth$reads,
        RPKM_scale=reported_scale,fitted_scale=inferred_scale,fitted_over_RPKM=inferred_scale/reported_scale,
        max_abs=max(abs(depth$counts-expected)),fraction_exact=mean(abs(depth$counts-expected)<.01),
        rnorm_base_median=median(y[usable]/x[usable]),rnorm_base_total=sum(y)/sum(x),
        N_prime_from_vmin=implied_depth,N_prime_over_N_bam=implied_depth/mapped,
        integer_multiple_frac=integer_rate,r_implied_bam=cor(implied,depth$counts),
        sum_bam_over_implied=sum(depth$counts)/sum(implied))
}
table <- rbindlist(results)
print(table[,.(label,mapped_reads,N_prime_from_vmin,integer_multiple_frac,r_implied_bam)])
write_precise(table,file.path(root,"depth_check.tsv"))
cat("Saved depth reconstruction to",root,"\n")

