# 29_visibility/section_29v02b_short_probe.R
# How did the hard mask first become visible before the full-index comparison?
# Unit    a 6 Mb probe on each of five mouse autosomes
# Inputs  29v02 installed FASTAs and 27f additional mask runs
# Outputs 29_visibility/historical/ short_reference_probe.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v02b_short_probe.R

# Historical diagnostic. The complete 04a–b check supersedes these windows.
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/window_features.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
primary <- paste0(Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),".fa")
other <- file.path(work,"reference_data/mm10.fa")
out <- "29_visibility/historical"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 29v02b.1  Count ambiguous and differing bases in fixed windows ----
# The probe log identifies the chromosomes, length and counts.
# Its command was absent. The common 4–10 Mb interval reproduced
# all five entries, with no other common hit on a 10 kb grid.
probes <- data.table(chrom=paste0("chr",c(1,2,9,13,19)),start=4000000L,end=10000000L)
measure <- function(i) {
  q <- probes[i]
  span <- GenomicRanges::GRanges(q$chrom,IRanges::IRanges(q$start+1L,q$end))
  a <- charToRaw(as.character(Rsamtools::scanFa(primary,param=span)[[1L]]))
  b <- charToRaw(as.character(Rsamtools::scanFa(other,param=span)[[1L]]))
  hard <- a==charToRaw("N")
  core <- b==charToRaw("N")
  extra <- sum(hard & !core)
  mask <- readRDS(file.path("27_esc/tables/regions/hidden",paste0(q$chrom,".rds")))
  stopifnot(length(a)==q$end-q$start,length(b)==length(a),
      hidden_bases(mask,q$start,q$end)==extra)
  cbind(q,bp=length(a),lab_N=sum(hard),core_N=sum(core),other_mismatch=sum(!hard & a!=b),extra_N=extra)
}
observed <- rbindlist(lapply(seq_len(nrow(probes)),measure))
print(observed)
write_precise(observed,file.path(out,"short_reference_probe.tsv"))
cat("Saved the preliminary reference comparison in",out,"\n")
