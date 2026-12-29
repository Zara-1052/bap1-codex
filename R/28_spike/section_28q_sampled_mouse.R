# 28_spike/section_28q_sampled_mouse.R
# How many concordant mouse pairs should be compared with the
# bacterial count from the same library?
# Unit: every fourth trimmed pair, before genotype comparisons.
# Inputs: 28n trimming receipts, surviving concordant mouse BAMs and
# the 20b alignment-field reader. All mouse contigs are eligible.
# Outputs: tables/mouse/ read-1 rates, position duplicates, lengths
# and the expanded estimated count for each trimmed prefix.
# Working directory: research/R
# Rscript 28_spike/section_28q_sampled_mouse.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("20_fragments/mate_table.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
root <- "28_spike/tables"
out <- file.path(root,"mouse")
dir.create(out,showWarnings=FALSE)
bam <- file.path(work,"scratch/opus/spike/bam")
mariner <- file.path(work,"environments/mariner_env")
samtools <- file.path(mariner,"bin/samtools")
decoder <- compile_bam_reader(mariner)
samples <- fread(file.path(root,"input/prefix_receipts.tsv"))
files <- file.path(bam,paste0(samples$library,".mouse_sub.bam"))

# 28q.1  Check both records before counting one read per proper pair ----
# The BAM is a positive subset. The denominator of the concordant
# rate comes from all sampled FASTQ pairs in the earlier receipt.
mouse_fragments <- function(path) {
  input <- read_alignments(path,"name",samtools,decoder)
  on.exit(if(isOpen(input)) close(input))
  parts <- list()
  repeat {
    batch <- alignment_block(input)
    reads <- batch$reads
    if (nrow(reads)) {
      odd <- seq.int(1L,nrow(reads),2L)
      even <- odd+1L
      first <- bitwAnd(reads[,"flag"],64L)>0L
      second <- bitwAnd(reads[,"flag"],128L)>0L
      if (!all(reads[even,"same_name"]==1L & first[odd]!=first[even]) ||
          !all(first!=second) || !all(bitwAnd(reads[,"flag"],0x906L)==2L))
        stop("Expected two concordant primary mates per name in ",path)
      a <- reads[first,,drop=FALSE]
      b <- reads[second,,drop=FALSE]
      stopifnot(all(a[,"tid"]==b[,"tid"]),all(a[,"pos"]==b[,"mpos"]))
      left <- pmin(a[,"pos"],a[,"mpos"])
      width <- abs(a[,"tlen"])
      parts[[length(parts)+1L]] <- data.table(tid=a[,"tid"],start=left,end=left+width,
              width,mapq=a[,"q"],mapq_pair=pmin(a[,"q"],b[,"q"]),
              span_difference=left+width-pmax(a[,"end"],b[,"end"]))
    }
    if (batch$last) break
  }
  rc <- close(input)
  on.exit(NULL)
  if (length(rc) && rc!=0L) stop("Incomplete alignment stream for ",path)
  rbindlist(parts)
}
first <- mouse_fragments(files[1L])
print(head(first))
cat(samples$library[1L],nrow(first),"concordant of",samples$mouse_sub_pairs[1L],"sampled pairs\n")

# 28q.2  Extrapolate the measured rate without rounding ----
# The historical mouse estimate included all MAPQ values. The MAPQ
# summary used read 1 only. Report also the paired-MAPQ sensitivity.
# Distinct intervals and the quartiles are diagnostics, not exclusions.
depths <- histograms <- list()
for (i in seq_len(nrow(samples))) {
  lib <- samples$library[i]
  d <- if(i==1L) first else mouse_fragments(files[i])
  sub <- samples$mouse_sub_pairs[i]
  trimmed <- samples$trimmed_pairs[i]
  rate <- nrow(d)/sub
  upper <- sum(d$mapq>=30L)
  both <- sum(d$mapq_pair>=30L)
  distinct <- uniqueN(d,by=c("tid","start","end"))
  quant <- quantile(d$width,c(.25,.5,.75),names=FALSE)
  stopifnot(nrow(d)<=sub,all(d$start>=0L),all(d$end>d$start))
  depths[[lib]] <- data.table(library=lib,trimmed_pairs=trimmed,mouse_sub_pairs=sub,
     n_concordant=nrow(d),mouse_concordant_rate=rate,mouse_mapq30_rate=upper/sub,
     mouse_pairs_est=rate*trimmed,mapq30_read1=upper,mapq30_both=both,distinct,
     mouse_sub_dup_fraction=1-distinct/nrow(d),mouse_frag_q25=quant[1L],
     mouse_frag_median=quant[2L],mouse_frag_q75=quant[3L],span_disagreement=sum(d$span_difference!=0L))
  histograms[[lib]] <- d[,.(library=lib,n=.N),by=width]
  cat(format(Sys.time()),lib,nrow(d),"concordant, estimated",format(round(rate*trimmed)),"\n")
}
result <- rbindlist(depths)
print(result[,.(sampled=sum(mouse_sub_pairs),observed=sum(n_concordant),
               min_rate=min(mouse_concordant_rate),max_rate=max(mouse_concordant_rate),
               discordant_length=sum(span_disagreement))])
write_precise(result,file.path(out,"mouse_depths.tsv"))
write_precise(rbindlist(histograms),file.path(out,"lengths.tsv.gz"))
cat("Saved mouse denominator calculations in",out,"\n")
