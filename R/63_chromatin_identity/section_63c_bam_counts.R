# 63_chromatin_identity/section_63c_bam_counts.R
# Does the Bap1 locus have fragments in each labeled control and mutant preparation?
# Unit    An overlapping read, read-one inferred template, or unique pair of template endpoints.
# Inputs  Indexed alignment paths from 63a and the mm10 marker windows used in 63b.
# Outputs 63_chromatin_identity/tables/bam_counts.tsv, mate_quality.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63c_bam_counts.R

source("shared/precision.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/bap1_fragments.R")
libraries <- read.delim("63_chromatin_identity/tables/libraries.tsv")
out <- "63_chromatin_identity/tables"
bams <- subset(libraries,source=="bam")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
stopifnot(all(file.exists(bams$path)))

# 1. Inspect one control. Counts from overlapping reads include both
# mates, whereas fragment counts use the midpoint of the inferred template.
example <- bams[bams$library=="ATAC_ctrl1",]
print(count_templates(example$path,locus_windows[1,]))
cat("Overlapping reads",count_reads(example$path,locus_windows[1,]),"\n")

# 2. Keep raw and collapsed counts side by side. A separate record
# identifies where the optional mate-quality tag was actually available.
measures <- parallel::mclapply(seq_len(nrow(bams)),function(i) count_library_locus(bams[i,]),
                               mc.cores=workers,mc.preschedule=FALSE)
errors <- which(!vapply(measures,is.list,TRUE))
if (length(errors)) stop(bams$library[errors[1]]," ",measures[[errors[1]]])
counts <- do.call(rbind,lapply(measures,"[[","count"))
tags <- do.call(rbind,lapply(measures,"[[","tags"))
stopifnot(identical(counts$library,bams$library),all(counts$col_core<=counts$frag_core))
print(table(tags$padded_regions_with_MQ))
write_precise(counts,file.path(out,"bam_counts.tsv"))
write_precise(tags,file.path(out,"mate_quality.tsv"))
cat(nrow(counts),"BAMs counted. Saved to",out,"\n")
