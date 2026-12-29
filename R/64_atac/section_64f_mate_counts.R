# 64_atac/section_64f_mate_counts.R
# Does the full-width table count each overlapping read or each overlapping pair?
# Unit    One primary alignment and its mate at an adult ATAC consensus region.
# Inputs  64a paired realignments, 64b peak SAF, 20b alignment decoder.
# Outputs 64_atac/alignments/<library>.rds with every per-interval count, depth and exclusion.
# From research/R in mariner_env run   Rscript 64_atac/section_64f_mate_counts.R

source("64_atac/read_assignment.R")
source("20_fragments/mate_table.R")
folder <- "64_atac/tables"
out <- Sys.getenv("ATAC_READ_OUTPUT","64_atac/alignments")
samples <- read.delim(file.path(folder,"libraries.tsv"))
saf <- read.delim(file.path(folder,"fullpeak.saf"))
subset <- Sys.getenv("ATAC_READ_LIBRARIES","")
mariner <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/mariner_env")
samtools <- file.path(mariner,"bin/samtools")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. The SAF includes chrX and chrY and follows the original full
# consensus order. Test the left-edge ambiguity separately. Verify
# that the full-width coordinates are disjoint before indexing them.
index <- index_full_peaks(saf)
print(head(saf))
if (nzchar(subset)) {
  ids <- strsplit(subset,",",fixed=TRUE)[[1]]
  stopifnot(all(ids %in% samples$library))
  samples <- samples[match(ids,samples$library),]
}
decoder <- compile_bam_reader(mariner)
cat("Reading",nrow(samples),"name-paired BAMs\n")

# 2. The helper counts an alignment once at each hit. In the paired
# comparison, two mates hitting the same peak contribute one. It
# also records the proper-pair-only counts used in the width check.
recount <- function(i) {
  x <- assign_atac(samples[i,],index,decoder,samtools)
  x$library <- samples$library[i]
  x$keys <- saf$GeneID
  print(x$depth)
  saveRDS(x,file.path(out,paste0(x$library,".rds")))
  x$qc
}
counts <- parallel::mclapply(seq_len(nrow(samples)),recount,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(vapply(counts,inherits,TRUE,what="try-error"))
if (length(bad)) stop(samples$library[bad[1]]," ",counts[[bad[1]]])
print(do.call(rbind,counts))
cat("Saved raw alignment assignment tables in",out,"\n")
