# 29_polycomb/section_29w03_mask_visibility.R
# How much of each measurement window is hidden in the laboratory alignment reference?
# Unit    A disjoint genomic interval and its aggregate by gene, position or summit.
# Inputs  27f mask runs, 29c10 measured windows and the hard-masked mm10 FASTA.
# Outputs 29_polycomb/tables/window_rna/ mask_windows, mask_units and visibility summaries.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29w03_mask_visibility.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/window_features.R")
out <- "29_polycomb/tables/window_rna"
mask <- "27_esc/tables/regions/hidden"
fasta <- paste0(Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),".fa")
regions <- readRDS("29_coding/tables/count_regions.rds")
decisions <- readRDS("29_polycomb/tables/eligibility/summits.rds")
chromosomes <- paste0("chr",1:19)

# 29w03.1  Keep the three comparison populations separate ----
# Centre the summit at precisely one measured base. The side
# intervals instead follow tile offsets. Gene interiors can have
# several pieces that must be pooled before taking the fraction.
central <- decisions[active==TRUE,.(chrom,start=center-2000L,end=center+2001L,
                              id=landmark,panel="summit",region="center")]
sides <- regions$flanks[,.(chrom,start,end,id=landmark,panel=side,region)]
setorder(sides,panel)
genes <- regions$separate[,.(chrom,start,end,id=ensembl,panel="gene",region=area)]
windows <- rbind(central,sides,genes)
setnames(windows,"id","key")
stopifnot(all(windows$start>=0L & windows$start<windows$end))
print(windows[,.(pieces=.N,sites=uniqueN(key)),by=.(panel,region)])

# 29w03.2  Subtract cumulative obscured bases at the two endpoints ----
# Confirm that the independent FASTA agrees at four positions per
# chromosome. The original gap exclusion removes unresolved sequence
# here, so every N in the chosen examples is an additional masked base.
hidden <- integer(nrow(windows))
checks <- list()
for (chr in chromosomes) {
  i <- which(windows$chrom==chr)
  z <- windows[i]
  m <- readRDS(file.path(mask,paste0(chr,".rds")))
  hidden[i] <- hidden_bases(m,z$start,z$end)
  check <- c(nrow(z)%/%12L+1L,nrow(z)%/%3L+1L,nrow(z)%/%2L+1L,nrow(z))
  query <- GenomicRanges::GRanges(chr,IRanges::IRanges(z$start[check]+1L,z$end[check]))
  bases <- Rsamtools::scanFa(fasta,param=query)
  counted <- as.numeric(Biostrings::letterFrequency(bases,"N"))
  stopifnot(all(counted==hidden[i[check]]))
  checks[[chr]] <- cbind(z[check],Ns=counted)
}
windows[,bp:=end-start]
windows[,masked:=hidden]
stopifnot(all(windows$masked>=0 & windows$masked<=windows$bp))
units <- windows[,.(bp=sum(bp),masked=sum(masked)),by=.(key,chrom,panel,region)]
units[,hidden_fraction:=masked/bp]
stopifnot(!anyDuplicated(units,by=c("key","panel","region")))

# 29w03.3  A midpoint or a flank can lose a different fraction of bases ----
description <- units[,.(n=.N,mean=mean(hidden_fraction),q10=quantile(hidden_fraction,.10),
           median=median(hidden_fraction),q90=quantile(hidden_fraction,.90),none=sum(masked==0),
           half=sum(hidden_fraction>=.5),entire=sum(hidden_fraction==1)),by=.(region,panel)]
print(description)
write_precise(windows,file.path(out,"mask_windows.tsv.gz"))
write_precise(units,file.path(out,"mask_units.tsv.gz"))
write_precise(description,file.path(out,"mask_unit_summary.tsv"))
write_precise(rbindlist(checks),file.path(out,"mask_queries.tsv"))
cat("Saved interval and unit-specific fractions in",out,"\n")
