# 67_snp_blocks/section_67p5_atac_flanks.R
# Is the small ATACmut1 carrier signal confined to the immediate Cre neighborhood?
# Unit    One ATAC library over a prespecified subinterval, then pooled comparisons.
# Inputs  67p2 summed regional observations with both capped and raw depth.
# Outputs 67_snp_blocks/regional/{first,s11,k6}/{atacmut1_core,atac_area_depth,window50}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67p5_atac_flanks.R

source("shared/precision.R")
out <- Sys.getenv("SNP_REGIONAL_OUTPUT","67_snp_blocks/regional")
ids <- c(paste0("ATACmut",1:6),paste0("ATACctrl",1:6))
areas <- data.frame(from=c(49L,54L,58L,64L,34L,62L,69L),to=c(52L,58L,62L,69L,37L,64L,72L))
data.table::setDTthreads(1L)

# 1. Aggregate contributions over each interval before division.
# A missing library stays missing. In the eleven-strain panel entire
# groups can be absent, making the pooled comparison undefined.
summarize_area <- function(d,lo,hi) {
  x <- subset(d,lib %in% ids & chrom=="chr8" & mb>=lo & mb<hi)
  grouped <- do.call(rbind,lapply(ids,function(id) {
    sample <- subset(x,lib==id)
    if (nrow(sample)==0L) return(data.frame(lib=id,a=NA,nn=NA,nq=NA,nalt=NA,n=NA))
    data.frame(lib=id,a=sum(sample$a),nn=sum(sample$nn),nq=sum(sample$nq),
               nalt=sum(sample$nalt),n=sum(sample$n))
  }))
  grouped$interval <- sprintf("chr8:%d-%d",lo,hi)
  grouped$fraction <- grouped$a/grouped$nn
  grouped
}
print_fractions <- function(x) paste(ifelse(is.na(x),"nan",sprintf("%.3f",x)),collapse=",")
contrast <- function(x) {
  other <- x[2:6,]
  depth <- sum(other$nn,na.rm=TRUE)
  expectation <- if (depth) .5*sum(other$nq,na.rm=TRUE)/depth else NA_real_
  pooled <- if (depth) sum(other$a,na.rm=TRUE)/depth else NA_real_
  data.frame(interval=x$interval[1],het_expect_mut2_6=expectation,
    ATACmut1=x$fraction[1],ATACmut1_reads=x$n[1],ATACmut2_6_pooled=pooled,
    ATACmut2_6_each=print_fractions(other$fraction),ATACctrl_each=print_fractions(x$fraction[7:12]),
    ratio_mut1_to_mut2_6=x$fraction[1]/pooled)
}

# 2. Compare each panel at the insertion, across the putative core
# and on either flank. Positions 62–64 Mb also carry non-B6 sequence
# in all August RING1B mutants. The chosen segments are exploratory.
for (label in c("first","s11","k6")) {
  folder <- file.path(out,label)
  measurements <- read.delim(file.path(folder,"window_calls.tsv.gz"))
  intervals <- Map(function(a,b) summarize_area(measurements,a,b),areas$from,areas$to)
  summaries <- do.call(rbind,lapply(intervals,contrast))
  if (label=="k6") print(intervals[[1]])
  print(summaries[c("interval","ATACmut1","ATACmut2_6_pooled","ratio_mut1_to_mut2_6")])
  write_precise(do.call(rbind,intervals),file.path(folder,"atac_area_depth.tsv"))
  write_precise(summaries,file.path(folder,"atacmut1_core.tsv"))

  # 3. The whole Mb immediately distal to the insertion is directly
  # recoverable. Sub-Mb boundaries at 49.66 and 49.835 require 67p.
  distal <- subset(measurements,chrom=="chr8" & mb==50)
  result <- data.frame(segment=rep("50-51",nrow(distal)),lib=distal$lib,genotype=distal$genotype,
    alt=distal$nalt,reads=distal$n,alt_frac_capped=distal$alt_frac)
  write_precise(result,file.path(folder,"window50.tsv"))
}
cat("Saved the seven regional ATAC comparisons in",out,"\n")
