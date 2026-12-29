# 67_snp_blocks/section_67r2_mismatch_maps.R
# Where do observed bases differ from unmasked mm10 in the earlier spike subsamples?
# Unit    A MAPQ 30 read assigned by its start, then tested bases in its 1 Mb window.
# Inputs  67b alignments, reference lengths and the earlier 21-library audit roster.
# Outputs 67_snp_blocks/redteam/mism/{library}.tsv and read_totals.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67r2_mismatch_maps.R

source("shared/precision.R")
source("67_snp_blocks/read_sites.R")
source("67_snp_blocks/mismatch_depth.R")
out <- Sys.getenv("MISMATCH_OUTPUT","67_snp_blocks/redteam/mism")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
libraries <- subset(read.delim("67_snp_blocks/tables/libraries.tsv"),depth=="subsampled")
# The batch list stopped at 20. The completion log also records a
# repeat of H3K27me1LateMut2 and an added H3K27me1LateMut3. Include
# each recorded physical library once in the 21-library analysis.
batch <- readLines(file.path(work,"scratch/opus/redteam/bamlist.txt"))
receipts <- readLines("../reviews/opus_redteam/logs/mismatch_bins.log")
source_bams <- unique(sub(" reads used .*","",grep(" reads used ",receipts,value=TRUE)))
cat(length(batch),"initial BAMs. Later files",setdiff(source_bams,batch),"\n")
stopifnot(all(batch %in% source_bams))
chromosomes <- paste0("chr",c(1:19,"X"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. The reassessment predates three subsamples from the larger SNP
# analysis. Keep this set fixed when comparing the original map.
selected <- basename(libraries$bam) %in% basename(source_bams)
print(libraries[!selected,c("lib","collection_date")])
bams <- libraries[selected,]
stopifnot(setequal(bams$bam,source_bams))
focus <- Sys.getenv("MISMATCH_LIBRARY")
if (nzchar(focus)) bams <- bams[bams$lib %in% strsplit(focus,",",fixed=TRUE)[[1]],]
stopifnot(nrow(bams)>0L)
lengths <- Rsamtools::scanBamHeader(bams$bam[1])[[1]]$targets[chromosomes]
size <- as.integer(lengths%/%1000000L+1L)
load_bam_decoder()

# 2. Trim three query bases per end and drop N and base quality below
# 30. The original excluded secondary and supplementary records but
# did not test proper-pair status. Keep a count of that distinction.
count_one <- function(i) {
  row <- bams[i,]
  target <- Rsamtools::scanBamHeader(row$bam)[[1]]$targets[chromosomes]
  if (!identical(target,lengths)) stop("Different reference lengths in ",row$lib)
  result <- count_mismatch_library(row,chromosomes,size)
  write_precise(result$values,file.path(out,paste0(row$lib,".tsv")))
  result$summary
}
reports <- parallel::mclapply(seq_len(nrow(bams)),count_one,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(reports,is.data.frame,TRUE))
if (length(failed)) stop(bams$lib[failed[1]]," ",reports[[failed[1]]])
totals <- do.call(rbind,reports)
print(totals)
write_precise(totals,file.path(out,"read_totals.tsv"))
cat("Saved",nrow(totals),"base-level comparisons to",out,"\n")
