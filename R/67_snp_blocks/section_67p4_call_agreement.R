# 67_snp_blocks/section_67p4_call_agreement.R
# Which chr8 library-level calls disagree between the segmentation and pileup approaches?
# Unit    One Mb and library from 30 Mb inclusive to 72 Mb exclusive, including developmental WT.
# Inputs  67h calls, primary per-window support columns and 67p2 independent calls.
# Outputs 67_snp_blocks/regional/{agreement,ambiguous,disagreements}.tsv and joint_calls.tsv.gz.
# From research/R run   Rscript 67_snp_blocks/section_67p4_call_agreement.R

source("shared/precision.R")
out <- Sys.getenv("SNP_REGIONAL_OUTPUT","67_snp_blocks/regional")
primary <- readRDS("67_snp_blocks/tables/library_windows.rds")
file <- Sys.getenv("SNP_DEPTHS","../reviews/opus_audit/snp_blocks/results/windows.tsv.gz")
key <- c("lib","chrom","mb")
fields <- c(key,"shared_site_alt_frac","shared_site_reads")
data.table::setDTthreads(1L)
evidence <- data.table::fread(file,select=fields,data.table=FALSE,na.strings=c("","NA"))
local <- subset(evidence,chrom=="chr8" & mb>=30 & mb<72)
i <- match(paste(local$chrom,local$mb,sep=":"),rownames(primary$dose))
j <- match(local$lib,colnames(primary$dose))
local$dose <- primary$dose[cbind(i,j)]
stopifnot(identical(!is.na(local$dose),local$shared_site_reads>=10L))

# 1. Count coverage losses separately. Each retained key is unique.
# The original agreement calculation excluded ambiguous independent
# calls, including all such calls in the suspected mixed library.
pairs <- totals <- ambiguous <- list()
for (version in c("first","s11","k6")) {
  d <- read.delim(file.path(out,version,"window_calls.tsv.gz"))
  stopifnot(!anyDuplicated(d[key]))
  uncertain <- subset(d,chrom=="chr8" & call=="ambiguous")
  if (nrow(uncertain)) {
    counts <- aggregate(mb~lib,uncertain,length)
    ambiguous[[version]] <- data.frame(version,lib=counts$lib,n=counts$mb)
  }
  x <- subset(d,chrom=="chr8" & mb>=30 & mb<72)
  y <- merge(x,local,by=key,all=TRUE)
  y$both <- !is.na(y$dose) & y$call %in% c("B6","carrier")
  y$mine_carrier <- y$call=="carrier"
  y$aud_carrier <- y$dose>0
  y$agree <- ifelse(y$both,y$mine_carrier==y$aud_carrier,NA)
  pairs[[version]] <- data.frame(version,y)
  totals[[version]] <- data.frame(version,represented=nrow(y),original=sum(!is.na(y$dose)),
    independent=sum(y$call %in% c("B6","carrier")),ambiguous=sum(y$call=="ambiguous",na.rm=TRUE),
    jointly_scored=sum(y$both),agreements=sum(y$agree,na.rm=TRUE),fraction=mean(y$agree,na.rm=TRUE))
}
numbers <- do.call(rbind,totals)
print(numbers)
write_precise(numbers,file.path(out,"agreement.tsv"))
write_precise(do.call(rbind,ambiguous),file.path(out,"ambiguous.tsv"))

# 2. Retain both raw indicators at every discrepancy. Agreement
# does not identify the correct algorithm in a marginal case.
overlap <- do.call(rbind,pairs)
discordant <- subset(overlap,both & !agree)
print(subset(discordant,version=="k6",select=c(lib,mb,nn,alt_frac,call,shared_site_reads,shared_site_alt_frac,dose)))
write_precise(discordant,file.path(out,"disagreements.tsv"))
write_precise(overlap,file.path(out,"joint_calls.tsv.gz"))
cat("Saved all compared and excluded windows in",out,"\n")
