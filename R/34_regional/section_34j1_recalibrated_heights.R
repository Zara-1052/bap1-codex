# 34_regional/section_34j1_recalibrated_heights.R
# Does re-estimating signal normalization change the inputs to 34e and 37l?
# Unit  one native 50 bp bin before any regional averaging
# Inputs  complete 02b tracks, 24zc height map, 34d bins and 37k1 intervals
# Outputs  34_regional/identity/{repeated_heights.rds,scaling_support.tsv}
# Working directory  research/R. Rscript 34_regional/section_34j1_recalibrated_heights.R
# Set BAP1_BINS to the complete regenerated 02b signal directory.

suppressPackageStartupMessages(library(data.table))
source("shared/measurements.R")
source("shared/precision.R")
source("24_offsets/early_heights.R")
setDTthreads(1L)
out <- "34_regional/identity"
dir.create(out,showWarnings = FALSE)
details <- fread("24_offsets/tables/identity/repeat_tracks.tsv")
heights <- readRDS("24_offsets/tables/identity/height_map.rds")
changed <- details[different > 0]
regions <- readRDS("34_regional/tables/multi25.rds")
loci <- readRDS("37_nuclear/tables/site_values.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(all(changed$track %in% intersect(names(regions),names(loci))))
print(changed[,.(version,mark,track,different,max_delta)])

# 34j1.1  Reproduce the 03b transfer through a float32 1 kb tile
# The regional analysis averages 25 such tiles. Each 37l measurement
# instead covers the original interval and keeps the double-precision mean.
measure_regions <- function(y,starts) {
    stopifnot(all(starts %% 25000L == 0L))
    left <- rep(starts,each = 25L) + seq.int(0L,24000L,by = 1000L)
    values <- float32(signal_mean(y,left,left + 1000L))
    tile <- matrix(values,ncol = 25L,byrow = TRUE)
    Reduce("+",as.list(as.data.frame(tile))) / 25
}
measure_track <- function(id) {
    versions <- c("recorded",changed[track == id,version])
    regional <- matrix(NA_real_,nrow(regions),length(versions),dimnames = list(NULL,versions))
    nuclear <- matrix(NA_real_,nrow(loci),length(versions),dimnames = list(NULL,versions))
    for (ch in paste0("chr",1:19)) {
        raw <- read_track(ch,id)
        i <- which(regions$chrom == ch)
        j <- which(loci$chrom == ch)
        for (name in versions) {
            y <- early_heights(raw,id,name,heights)
            if (name == "recorded") stopifnot(all(y == raw))
            regional[i,name] <- measure_regions(y,regions$start[i])
            nuclear[j,name] <- signal_mean(y,loci$start[j],loci$end[j])
        }
    }
    stopifnot(all(regional[,"recorded"] == regions[[id]]),all(nuclear[,"recorded"] == loci[[id]]))
    cat(id,nrow(regional),"bins and",nrow(nuclear),"nuclear assay intervals checked\n")
    list(regional = regional,nuclear = nuclear)
}

# 34j1.2  Record which files need a modified measurement in each version
# A changed target percentile can affect the controls. The other files
# use their original means, even if the analysis changes their mark name.
ids <- unique(changed$track)
all <- parallel::mclapply(ids,measure_track,mc.cores = workers,mc.preschedule = FALSE)
names(all) <- ids
failed <- ids[!vapply(all,is.list,TRUE)]
if (length(failed)) { print(all[[failed[1]]]); stop("Missing measurement for ",failed[1]) }
counts <- rbindlist(lapply(names(all),function(id) {
    rbindlist(lapply(names(all[[id]]),function(panel) {
        scores <- all[[id]][[panel]]
        data.table(track = id,panel,version = colnames(scores),n = nrow(scores),
                 altered = colSums(scores != scores[,"recorded"]),
                 max_abs = apply(abs(scores - scores[,"recorded"]),2L,max))
    }))
}))
print(counts)
write_precise(counts,file.path(out,"scaling_support.tsv"))
saveRDS(all,file.path(out,"repeated_heights.rds"))
cat("Saved the recalibrated 25 kb and nuclear-panel measurements under",out,"\n")
