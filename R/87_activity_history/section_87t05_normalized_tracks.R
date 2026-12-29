# 87_activity_history/section_87t05_normalized_tracks.R
# Does normalization of the lab BigWigs alter the apparent age interaction?
# Unit: an acetylation track at one of the two panels' selected sites.
# Inputs: 02b grids, 20f fingerprints and 87t04 ordered sample and site keys.
# Outputs: tables/ac_tracks.tsv, track_means.rds and track_ratios.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t05_normalized_tracks.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("shared/measurements.R")
maps <- "20_fragments/tables"
catalog <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
sites <- load_history("audit_sites")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The public and track names differ. Follow the 20f fingerprint
# assignments and require each primary track and sample exactly once.
early <- read.delim(file.path(maps,"H3K27acEarly_mapping.tsv"))
adult <- read.delim(file.path(maps,"H3K27acLate_mapping.tsv"))
keys <- bind_rows(select(early,sample,track),select(adult,sample,track))
tracks <- catalog %>% filter(mark=="ac",role=="primary") %>% select(track,path)
libraries <- samples %>% left_join(keys,by="sample",relationship="one-to-one") %>%
   left_join(tracks,by="track",relationship="one-to-one")
stopifnot(!anyNA(libraries),setequal(libraries$track,tracks$track))
write_precise(libraries,file.path(history_tables,"ac_tracks.tsv"))

# 2. Rebuild the bases inside [center−500, center+501) from the
# complete, contiguous 50 bp grid verified in 02b. No site has a gap
# to fill. The zero-filled analysis summed single-precision heights.
# Keep the original float32 order for this arithmetic, and the double
# mean of the covered bases for comparison.
track_means <- function(i) {
  np <- reticulate::import("numpy",convert=FALSE)
  key <- libraries$track[i]
  zero <- covered <- rep(NA_real_,nrow(sites))
  for (chr in paste0("chr",1:19)) {
    signal <- read_track(chr,key)
    rows <- which(sites$chrom==chr)
    bases <- outer(-500L:500L,sites$center[rows],"+")
    bin <- bases %/% 50L+1L
    height <- matrix(signal[bin],nrow=1001L)
    stopifnot(!anyNA(height),min(bases)>=0L)
    covered[rows] <- colMeans(height)
    zero[rows] <- array_from_file(np$mean(np$asfortranarray(height,dtype="float32"),axis=0L))
  }
  cat(key,range(zero),"signal units\n")
  list(zero=zero,covered=covered)
}
results <- parallel::mclapply(seq_len(nrow(libraries)),track_means,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(libraries$sample[bad[1]]," ",results[[bad[1]]])
names(results) <- libraries$sample
zero <- do.call(cbind,lapply(results,"[[","zero"))
covered <- do.call(cbind,lapply(results,"[[","covered"))
stopifnot(all(abs(zero-covered)<2e-6*(1+abs(covered))))
saveRDS(list(zero=zero,covered=covered),file.path(history_tables,"track_means.rds"))

# 3. A large library-wide multiplier cancels inside the same track.
# This comparison uses only Frank's two strict classes.
frank <- sites$panel=="frank"
late <- frank & sites$label=="Late"
early <- frank & sites$label=="Early"
ratio <- function(x) log2(colMeans(x[late,])/colMeans(x[early,]))
summary <- libraries %>% select(sample,track,path) %>%
   mutate(RoM_zero=ratio(zero),RoM_covered=ratio(covered))
print(summary[,c("sample","RoM_zero","RoM_covered")])
write_precise(summary,file.path(history_tables,"track_ratios.tsv"))
cat("Largest log2 difference from float32 reduction",max(abs(summary$RoM_zero-summary$RoM_covered)),"in",history_tables,"\n")
