# 67_snp_blocks/section_67p_panel_windows.R
# What does each regional pileup contribute to the carrier and Bap1 checks?
# Unit    One allele-informative SNP per library, then a 1 Mb sum or insertion flank.
# Inputs  Complete 67o2 regional allele files and 67b library labels.
# Outputs 67_snp_blocks/regional_from_sites/{k6,s11,first} and independent chr14 counts.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67p_panel_windows.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("67_snp_blocks/pileup_sites.R")
source("67_snp_blocks/review_calls.R")
root <- "67_snp_blocks/pileup/full"
out <- "67_snp_blocks/regional_from_sites"
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
bits <- review_order(read.delim("67_snp_blocks/mgp_files.tsv"))
if (!file.exists(file.path(root,"counts/alignment_counts.tsv")))
  stop("Full regional pileups absent. Use 67p2 with the retained regional sums.")
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
positions <- readRDS(file.path(root,"regional_positions.rds"))
regional <- review_sites(file.path(root,"counts/regional_positions"),libraries$lib)
first <- review_sites(file.path(root,"counts/regional_first"),libraries$lib)

# 1. The first release covered only shared11 positions. Later,
# all regional positions were counted before applying either filter.
# Keep both routes even where the final measured classes coincide.
definitions <- c(k6=6L,s11=11L,first=11L)
for (label in names(definitions)) {
  d <- if (label=="first") first else regional
  z <- review_sums(d,definitions[[label]])
  dest <- file.path(out,label)
  dir.create(dest,showWarnings=FALSE)
  write_precise(z,file.path(dest,"window_calls.tsv.gz"))
  cat(label,nrow(z),"windows before the minimum depth screen\n")

  # 2. The mb=49 result includes the insertion. Keep the two flanks
  # and Mb 50 separate. A segment with no observed sites has no rows.
  breaks <- data.frame(segment=c("49.00-49.66","49.835-50.00","50-51"),
                       lo=c(49e6,49835000,50e6),hi=c(49660000,50e6,51e6))
  supported <- subset(d,chrom=="chr8" & n_classical>=definitions[[label]] & !b6sub_alt & n>0L)
  segments <- lapply(seq_len(nrow(breaks)),function(i) {
    x <- subset(supported,pos1>breaks$lo[i] & pos1<=breaks$hi[i])
    if (!nrow(x)) return(NULL)
    y <- aggregate(cbind(a,nn,nalt,n)~lib,capped_sites(x),sum)
    y <- y[order(y$lib,method="radix"),]
    data.frame(segment=breaks$segment[i],lib=y$lib,genotype=libraries$genotype[match(y$lib,libraries$lib)],
               alt=y$nalt,reads=y$n,alt_frac_capped=y$a/y$nn)
  })
  boundary <- do.call(rbind,segments)
  if (is.null(boundary)) boundary <- data.frame(segment=character(),lib=character(),
    genotype=character(),alt=integer(),reads=integer(),alt_frac_capped=numeric())
  write_precise(boundary,file.path(dest,"window49_detail.tsv"))
}

# 3. Count uncapped 129-informative observations and the number of
# distinct positions. Unlike the primary audit, a variant ALT in
# *either* B6 substrain fails this regional definition.
m129 <- sum(bits[c("129S1_SvImJ","129P2_OlaHsd","129S5SvEvBrd")])
informative <- function(d) with(d,chrom=="chr14" & pos1>30e6 & pos1<=32e6 &
                                  bitwAnd(mask,m129)>0 & !b6sub_alt & !labN)
local <- regional[informative(regional) & regional$n>0,]
power <- aggregate(cbind(nalt,n)~lib,local,sum)
power$sites <- aggregate(pos1~lib,local,length)$pos1
power$genotype <- libraries$genotype[match(power$lib,libraries$lib)]
cat(sum(informative(positions)),"eligible,",length(unique(local$pos1)),"observed and",
    sum(power$nalt),"ALT of",sum(power$n),"observations\n")
write_precise(power,file.path(out,"bap1_129.tsv"))

# 4. At the private B6N positions, keep reference and ALT separate
# and include all three genotype labels where a site was observed.
b6n <- subset(regional,chrom=="chr14" & mask==bits[["C57BL_6NJ"]] &
              n>0 & pos1>28e6 & pos1<35e6)
b6n$genotype <- libraries$genotype[match(b6n$lib,libraries$lib)]
local <- aggregate(cbind(nalt,nref)~pos1+genotype,b6n,sum)
all <- expand.grid(pos1=sort(unique(b6n$pos1)),genotype=sort(unique(b6n$genotype)))
local <- merge(all,local,all.x=TRUE)
local[is.na(local)] <- 0
print(aggregate(cbind(nalt,nref)~genotype,local,sum))
write_precise(local,file.path(out,"b6nj_chr14.tsv"))
cat("Use SNP_REGIONAL_INPUT=",out," in 67p2\n",sep="")
