# 63_chromatin_identity/section_63b_bigwig_counts.R
# Can normalized laboratory tracks recover comparable counts at Bap1?
# Unit    Track height in multiples of the smallest positive 50 bp signal unit.
# Inputs  63a library list and laboratory BigWigs in the normalization directory.
# Outputs 63_chromatin_identity/tables/bigwig_counts.tsv, bigwig_chromosomes.tsv, windows.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63b_bigwig_counts.R

source("shared/formats.R")
source("shared/precision.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/track_counts.R")
out <- "63_chromatin_identity/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
tracks <- subset(libraries,source=="bigwig")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. Split the shared promoter from the remaining flank. The width is
# the length of [start,end), including 2,759 bp for the deleted core.
print(data.frame(locus_windows,width=locus_windows$end-locus_windows$start))
write_precise(locus_windows,file.path(out,"windows.tsv"))
stopifnot(all(file.exists(tracks$path)))

# 2. For each track infer the unit on chr14:30–33 Mb. A clipped bin
# contributes height × overlap in bp / 50 / unit. This yields read-bin
# overlaps. Section 63e calibrates their relationship to fragments.
measurements <- parallel::mclapply(seq_len(nrow(tracks)),function(i) count_track(tracks[i,]),
                                   mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(measurements,is.list,TRUE))
if (length(bad)) stop(tracks$library[bad[1]]," ",measurements[[bad[1]]])
counts <- do.call(rbind,lapply(measurements,"[[","count"))
chromosomes <- do.call(rbind,lapply(measurements,"[[","areas"))
stopifnot(identical(counts$library,tracks$library))
print(head(counts[c("library","role","unit","unit_dev","bw_core","bw_Ldist","bw_prom","bw_R")]))
cat(nrow(counts),"tracks. Maximum relative unit error",max(counts$unit_dev),"\n")
cat("Largest chromosome total difference before normalization",
    max(abs(chromosomes$stored-chromosomes$double),na.rm=TRUE),"50 bp units\n")
write_precise(counts,file.path(out,"bigwig_counts.tsv"))
write_precise(chromosomes,file.path(out,"bigwig_chromosomes.tsv"))
cat("Saved BigWig measurements to",out,"\n")
