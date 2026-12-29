# 29_specificity/section_29sp02_lab_coverage.R
# What signal was measured across each gene segment and historical reference interval?
# Unit    an area-weighted mean per segment and adult laboratory track
# Inputs  29sp01 measurement windows, 02b 50 bp HDF5 tracks and 29a2 previous reference measurements
# Outputs 29_specificity/tables/ regions.rds and profile_tracks.tsv
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp02_lab_coverage.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
out <- specific_root
regions <- fread(file.path(out,"measurement_windows.tsv.gz"))
prior <- fread("29_polycomb/tables/legacy/late_reference.tsv.gz")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 29sp02.1  Integrate each measured interval including its partial 50 bp bins ----
# The short first and last bins contribute only their overlapping
# bases. Keep all 76 registered tracks at this stage. Contrasts
# below use the assay-specific primary columns.
one_chr <- function(chr) {
  i <- which(regions$chrom==chr)
  x <- regions[i]
  values <- chromatin_means(chr,x$start,x$end,names_all,bins)
  stopifnot(all(vapply(values,function(y)all(is.finite(y) & y>=0),TRUE)))
  cat(chr,nrow(x),"regions",ncol(values),"tracks\n")
  cbind(index=i,as.data.table(values))
}
parts <- parallel::mclapply(autos,one_chr,mc.cores=workers,mc.preschedule=FALSE)
if (any(vapply(parts,inherits,TRUE,"try-error"))) stop("Inspect failed chromosome")
observed <- rbindlist(parts)[order(index)]
stopifnot(identical(observed$index,seq_len(nrow(regions))))
signals <- cbind(regions,observed[,!"index"])

# 29sp02.2  Compare H3K27me3 against the independent 29a2 calculation ----
# The reference panel has single precision. The earlier measurement
# kept double precision before export. Check both values.
main <- signals[region=="reference"]
stopifnot(identical(main$center,prior$center))
tracks <- c(profile_ids("me3","ctrl"),profile_ids("me3","mut"))
for (track in tracks) {
  delta <- max(abs(main[[track]]-prior[[track]]))
  stopifnot(all(abs(main[[track]]-prior[[track]])<=1e-7+2e-6*abs(prior[[track]])))
  cat(track,"largest difference after binary32 storage",delta,"\n")
}
print(signals[landmark==signals$landmark[1L],c("part",tracks[1:2]),with=FALSE])
saveRDS(signals,file.path(out,"regions.rds"))
write_precise(adult[,.(track,stage,mark,condition,replicate,role)],file.path(out,"profile_tracks.tsv"))
cat("Saved",nrow(signals)*length(names_all),"laboratory measurements in",out,"\n")
