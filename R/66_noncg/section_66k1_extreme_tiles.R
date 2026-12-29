# 66_noncg/section_66k1_extreme_tiles.R
# Which 10 kb regions show the strongest positive and negative pilot CA shifts?
# Unit  a full 10 kb autosomal tile observed in every pilot mouse
# Inputs  66g2 feature tables, 02b assay catalog
# Outputs  66_noncg/tables/{tile_selection.rds,intratile_selection.tsv,
#          intratile_tracks.tsv} and 66_noncg/motifs/chosen.rds
# Working directory  research/R. Rscript 66_noncg/section_66k1_extreme_tiles.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/feature_tables.R")
source("66_noncg/pilot_measurements.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
folder <- "66_noncg/motifs"
dir.create(folder,showWarnings = FALSE)
selectors <- c("emseq_CAother","wgbs_CAother","emseq_CA","wgbs_CA")
coverage <- c("CA","CAC","CC","CAother")
fields <- c("chr","row","start","end","width","signal_ok","ncg","cg_coverage","fold5","GCpct","nref","n_gc_base",
            paste0("n_",context_names),paste0(selectors,"_diff"),
            paste("emseq",coverage,"min",sep = "_"),paste("wgbs",coverage,"min",sep = "_"))
tiles <- read_features("tile",fields)

# 66k1.1  Withhold CAC change from the first two selectors
# All selectors still require coverage for total CA, non-CAC CA and CC.
# The pilot within-mouse minimum belongs to each chemistry separately.
base <- with(tiles,signal_ok & width == 10000L & ncg >= 10L & 10*ncg >= 7*nref)
enough <- list(emseq = with(tiles,emseq_CA_min >= 50L & emseq_CAother_min >= 25L & emseq_CC_min >= 25L),
               wgbs = with(tiles,wgbs_CA_min >= 10L & wgbs_CAother_min >= 5L & wgbs_CC_min >= 5L))
population <- chosen <- list()
for (name in selectors) {
    method <- strsplit(name,"_",fixed = TRUE)[[1]][1]
    x <- tiles[[paste0(name,"_diff")]]
    good <- which(base & enough[[method]] & is.finite(x))
    # Linear interpolation on the original stored float32 changes.
    np <- reticulate::import("numpy",convert = FALSE)
    cuts <- array_from_file(np$quantile(np$array(x[good],dtype = "float32"),c(.1,.9)))
    rank <- integer(nrow(tiles))
    rank[good[x[good] <= float32(cuts[1])]] <- -1L
    rank[good[x[good] >= float32(cuts[2])]] <- 1L
    stopifnot(cuts[1] < cuts[2],all(rank[-good] == 0L))
    tiles[, (name) := rank]
    population[[name]] <- good
    chosen[[name]] <- data.table(selector = name,n_eligible = length(good),
                  lower = cuts[1],upper = cuts[2],n_low = sum(rank < 0L),n_high = sum(rank > 0L))
}
summary <- rbindlist(chosen)
print(summary)
retained <- tiles[rowSums(abs(as.matrix(tiles[,..selectors]))) > 0L]
stopifnot(!anyDuplicated(retained,by = c("chr","row")),all(retained$start %% 10000L == 0L))
saveRDS(list(keys = tiles[,.(chr,row,start)],eligible = population),file.path(out,"tile_selection.rds"))
saveRDS(retained,file.path(folder,"chosen.rds"))
write_precise(summary,file.path(out,"intratile_selection.tsv"))

# 66k1.2  The chromatin panel includes all GST batches and ages
# The other controls enter only as primary adult libraries.
catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv",colClasses = c(batch = "character"),na.strings = c("NA",""))
tracks <- catalog[mark == "gst" | (stage == "adult" & role == "primary" &
                         mark %in% c("atac","ub","ac","me3","k36me2"))]
stopifnot(!anyDuplicated(tracks$track))
print(tracks[,.N,by = .(stage,mark,role)])
write_precise(tracks,file.path(out,"intratile_tracks.tsv"))
cat("Saved",nrow(retained),"distinct extreme tiles and",nrow(tracks),"library identities\n")
