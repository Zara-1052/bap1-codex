# 66_noncg/section_66k2_motif_moments.R
# Within a selected 10 kb tile, do motif counts explain the local distribution of signal?
# Unit  a measured 100, 200 or 500 bp segment within its parent tile
# Inputs  66k1 tiles and tracks, 02b 50 bp grids, mm10 FASTA and index
# Outputs  66_noncg/motifs/{chr}.rds with counts, fitted sums and support
# Working directory  research/R. Rscript 66_noncg/section_66k2_motif_moments.R
# Set BAP1_BINS to the complete 02b grid directory on EC2.

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/segment_motifs.R")
setDTthreads(1L)
folder <- "66_noncg/motifs"
reference <- file.path(Sys.getenv("WORK","/data2/codex/work"),"reference_data/mm10.fa")
sizes <- fread(paste0(reference,".fai"),header = FALSE)
tracks <- fread("66_noncg/tables/intratile_tracks.tsv")
selected <- readRDS(file.path(folder,"chosen.rds"))
autosomes <- paste0("chr",1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste(autosomes,collapse = ",")),",",fixed = TRUE)[[1L]]
stopifnot(all(targets %in% autosomes))

# 66k2.1  Compare two segments in the same genomic background
# The response is normally local signal divided by its own tile average.
# A log response asks whether a different scale changes the comparison.
aggregate_segments <- function(data,raw_counts,raw_signal,means,width,score) {
    size <- width %/% 100L
    segment <- (seq_len(nrow(raw_counts))-1L) %/% size + 1L
    tile <- rep(seq_len(nrow(data)),each = tile_size %/% width)
    counts <- if (size == 1L) raw_counts else rowsum(raw_counts,segment,reorder = FALSE)
    signal <- if (size == 1L) raw_signal else rowsum(raw_signal,segment,reorder = FALSE) / size
    if (score == "ratio") {
        # Means of zero never enter a fit. Keep placeholders until the
        # complete-coverage mask for each assay panel has been specified.
        denominator <- means
        denominator[denominator <= 0] <- 1
        signal <- signal / denominator[tile, ,drop = FALSE]
        z <- rowsum(signal,tile,reorder = FALSE) / (tile_size %/% width)
        stopifnot(max(abs(z[means > 0] - 1)) < 1e-7)
    } else signal <- log2(signal + .25)
    list(counts = counts,signal = signal,tile = tile)
}

# 66k2.2  Only the main EM selector is used for log and GST-only models
# The zero-CG sensitivity removes segments with a forward dyad C before
# centering. A tile must still contain at least two eligible segments.
fit_segments <- function(ch,data,z,valid,assays,width,score) {
    selectors <- if (assays == "gst_only" || score == "log") tile_selectors[1L] else tile_selectors
    subsets <- if (width == 500L) "all" else c("all","zero_CG")
    records <- matrices <- list()
    for (subset in subsets) {
        covered <- if (subset == "all") rep(TRUE,length(z$tile)) else z$counts[,"CG"] == 0L
        for (name in selectors) for (direction in c(-1L,1L)) {
            candidate <- data[[name]] == direction
            use <- (candidate & valid)[z$tile] & covered
            fit <- center_segments(z$counts,z$signal,z$tile,use)
            id <- paste(assays,width,score,subset,name,direction,sep = "_")
            matrices[[paste0(id,"_xx")]] <- fit$xx
            matrices[[paste0(id,"_xy")]] <- fit$xy
            records[[id]] <- data.table(chr = ch,tracks = assays,width,score,subset,selector = name,direction,
                           n_candidate = sum(candidate),n_tile = fit$tiles,n_segment = fit$segments)
            records[[id]][,key := id]
        }
    }
    list(matrices = matrices,records = rbindlist(records))
}

# 66k2.3  Derive every scale anew from the same fine-resolution signals
# A positive mean in every measured library is necessary for the full
# panel. The GST-only sensitivity uses the smaller assay denominator.
for (ch in targets) {
    data <- selected[chr == ch]
    stopifnot(all(data$end - data$start == tile_size))
    sequence <- scanFa(reference,GRanges(ch,IRanges(1L,sizes[V1 == ch,V2])))[[1]]
    counts <- count_segments(data,sequence)
    rm(sequence)
    raw <- read_segments(ch,data,tracks$track)
    tile <- rep(seq_len(nrow(data)),each = tile_segments)
    means <- rowsum(raw,tile,reorder = FALSE) / tile_segments
    groups <- list(all_assays = seq_len(nrow(tracks)),gst_only = which(tracks$mark == "gst"))
    totals <- records <- support <- list()
    for (assays in names(groups)) {
        j <- groups[[assays]]
        valid <- matrixStats::rowMins(means[,j,drop = FALSE]) > 0
        support[[assays]] <- valid
        cat(ch,assays,sum(valid),"of",nrow(data),"tiles with all positive means\n")
        widths <- if (assays == "all_assays") c(100L,200L,500L) else 200L
        for (width in widths) {
            scores <- if (assays == "all_assays" && width == 200L) c("ratio","log") else "ratio"
            for (score in scores) {
                z <- aggregate_segments(data,counts,raw[,j,drop = FALSE],means[,j,drop = FALSE],width,score)
                if (width == 200L && score == "ratio" && assays == "all_assays") {
                    index <- which(valid & data$emseq_CAother == 1L)[1L]
                    rows <- head(which(z$tile == index),4L)
                    print(data[index,.(chr,start,end,emseq_CAother_diff)])
                    print(cbind(z$counts[rows,c("CAC","CTC","CG")],z$signal[rows,1:2]))
                }
                fit <- fit_segments(ch,data,z,valid,assays,width,score)
                totals <- c(totals,fit$matrices)
                records[[paste(assays,width,score)]] <- fit$records
                rm(z)
                invisible(gc(FALSE))
            }
        }
    }
    records <- rbindlist(records)
    stopifnot(!anyDuplicated(records$key),length(totals) == 2L*nrow(records))
    saveRDS(list(records = records,matrices = totals,support = support,tiles = data[,.(chr,row,start)]),
             file.path(folder,paste0(ch,".rds")))
    cat("Saved",ch,nrow(records),"comparisons in",folder,"\n")
    rm(data,counts,raw,means,totals,records)
    invisible(gc(FALSE))
}
