# 67_snp_blocks/section_67q_genome_calls.R
# Do autosomal k6 pileups indicate a second locus associated with genotype?
# Unit    A covered autosomal 1 Mb library window, with each site capped at 20 observations.
# Inputs  Surviving genome-wide depth sums or 67o2 full output, 67b libraries and 67h animal labels.
# Outputs 67_snp_blocks/genome/{historical,ratio}/genome_window_calls.tsv.gz and boundary.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67q_genome_calls.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("67_snp_blocks/review_calls.R")
screen <- Sys.getenv("SNP_PILEUP_PANEL","retained")
out <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
pileups <- "67_snp_blocks/pileup/full/counts/k6_autosomal"
old <- "../reviews/opus_audit/snp_blocks/verify/results/genome_window_calls.tsv.gz"
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
animals <- read.delim("67_snp_blocks/tables/animals.tsv")
labels <- animal_labels(libraries,animals)
fields <- c("chrom","mb","a","nn","nq","lib")
data.table::setDTthreads(1L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. The first twelve k6 pileups were ATAC. The combined release
# read all libraries in 67b order. Do not load any archived calls,
# labels or carrier probabilities when starting with the older sums.
if (screen=="full") {
  by_library <- lapply(libraries$lib,function(id) {
    sites <- review_sites(pileups,id)
    stopifnot(!any(sites$chrom=="chrX"))
    result <- review_sums(sites,6L)
    cat(id,nrow(result),"supported autosomal windows\n")
    result[fields]
  })
  genome <- do.call(rbind,by_library)
} else {
  genome <- data.table::fread(old,select=fields,data.table=FALSE)
}
stopifnot(identical(unique(genome$lib),libraries$lib),!anyDuplicated(genome[c("lib","chrom","mb")]),
          !any(genome$chrom=="chrX"),all(genome$nq>0))
write_precise(genome,file.path(out,"sums.tsv.gz"))

# 2. Divide the observed fraction by the expected heterozygous
# fraction. A grey-zone result below 0.4 remains ambiguous. Retain
# that category even though the genome test counts it as noncarrier.
called <- review_dosage(genome,"k6")
j <- match(called$lib,labels$lib)
called$animal <- labels$animal[j]
called$genotype <- labels$genotype[j]
print(table(called$call))
historical <- called[c(fields,"r","call","animal","genotype")]
dir.create(file.path(out,"historical"),showWarnings=FALSE)
write_precise(historical,file.path(out,"historical/genome_window_calls.tsv.gz"))

# 3. Mathematically the expression simplifies to 2*a/nq. On the
# retained sums a window exactly at 0.4 can land just below it after
# two divisions. Quantify the effect as an arithmetic sensitivity.
# The unpublished precision of per-site counts is unknown.
ratio <- historical
ratio$r <- 2*ratio$a/ratio$nq
ratio$call <- with(ratio,ifelse(nn<20,"unmeasured",ifelse(r>=.4,"carrier",
                      ifelse(r<.15,"B6","ambiguous"))))
changed <- ratio$call!=historical$call
border <- data.frame(historical[changed,],ratio=ratio$r[changed],alternative=ratio$call[changed])
print(border,digits=17L)
dir.create(file.path(out,"ratio"),showWarnings=FALSE)
write_precise(ratio,file.path(out,"ratio/genome_window_calls.tsv.gz"))
write_precise(border,file.path(out,"boundary.tsv"))
cat("Saved",nrow(historical),"original and alternate assignments to",out,"\n")
