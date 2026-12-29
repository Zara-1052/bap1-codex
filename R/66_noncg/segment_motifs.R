# Read sequence and measured signal on a common 100 bp grid. Each
# function returns one row per segment, in tile and then offset order.
source("66_noncg/pilot_measurements.R")
tile_selectors <- c("emseq_CAother","wgbs_CAother","emseq_CA","wgbs_CA")
motif_names <- c(context_names,"CG")
tile_size <- 10000L
tile_segments <- 100L

# Assign each reference cytosine by its own base. A reverse-strand CH
# uses the G on the reference. Each CG dyad contributes only its forward C.
count_segments <- function(data,sequence,chunk = 200L) {
    n <- nrow(data)
    ref <- padded_reference(sequence)
    counts <- matrix(0L,n*tile_segments,length(motif_names),dimnames = list(NULL,motif_names))
    for (first in seq.int(1L,n,by = chunk)) {
        rows <- first:min(n,first+chunk-1L)
        p <- rep(data$start[rows],each = tile_size) + (seq_len(tile_size)-1L)
        base <- base_code[as.integer(ref[p+3L])+1L]
        i <- which(base %in% 1:2)
        code <- match(context_at(ref,p[i]),context_codes)
        group <- (i-1L) %/% 100L + 1L
        n_segment <- length(rows)*tile_segments
        cell <- group + (code-1L)*n_segment
        dest <- (first-1L)*tile_segments + seq_len(n_segment)
        counts[dest,seq_along(context_codes)] <- matrix(tabulate(cell,n_segment*12L),nrow = n_segment)
        cg <- which(base == 1L & base_code[as.integer(ref[p+4L])+1L] == 2L)
        counts[dest,"CG"] <- tabulate((cg-1L) %/% 100L+1L,n_segment)
    }
    totals <- rowsum(counts,rep(seq_len(n),each = tile_segments),reorder = FALSE)
    stopifnot(all(totals[,"CG"] == data$nref),
         all(totals[,context_names] == as.matrix(data[,paste0("n_",context_names),with = FALSE])))
    counts
}
read_segments <- function(ch,data,tracks) {
    # Each step averages adjacent 50 bp bins at the stored float precision.
    n <- nrow(data) * tile_segments
    values <- matrix(0,n,length(tracks),dimnames = list(NULL,tracks))
    first <- rep(data$start %/% 50L,each = tile_segments) + seq.int(1L,199L,by = 2L)
    for (j in seq_along(tracks)) {
        raw <- read_track(ch,tracks[j])
        values[,j] <- float32(raw[first]+raw[first+1L]) / 2
    }
    stopifnot(all(is.finite(values)))
    values
}

# Require two usable segments per selected tile. Center motifs and
# each signal on the same surviving segments. These crossproducts are
# sufficient for the later per-sample regression and chromosome deletions.
center_segments <- function(counts,values,tiles,include) {
    used <- which(include)
    groups <- tiles[used]
    eligible <- tabulate(groups) > 1L
    rows <- used[eligible[groups]]
    group <- tiles[rows]
    id <- match(group,unique(group))
    n <- tabulate(id)
    stopifnot(min(n) >= 2L)
    center <- function(v) {
        selected <- v[rows, ,drop = FALSE]
        means <- rowsum(selected,id,reorder = FALSE) / n
        centered <- selected - means[id, ,drop = FALSE]
        stopifnot(max(abs(colMeans(centered))) < 1e-9)
        centered
    }
    x <- center(counts)
    y <- center(values)
    list(xx = crossprod(x),xy = crossprod(x,y),tiles = length(n),segments = length(rows))
}
