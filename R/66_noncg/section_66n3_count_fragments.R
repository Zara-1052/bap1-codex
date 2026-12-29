# 66_noncg/section_66n3_count_fragments.R
# Do fragment lengths, endpoints or duplicate removal alter the GST comparison?
# Unit  one fragment midpoint or two fragment ends per library and interval set
# Inputs  66n1 autosomal fragment index and 66n2 interval memberships
# Outputs  66_noncg/fragments/{track}_counts.rds with chromosome checks
# Working directory  research/R. Rscript 66_noncg/section_66n3_count_fragments.R
# Use NONCG_GST_TRACKS to restrict the work to comma-separated library IDs.

suppressPackageStartupMessages(library(data.table))
source("66_noncg/GST_fragments.R")
source("shared/intervals.R")
setDTthreads(1L)
catalog <- gst_files(gst_catalog())
h5 <- reticulate::import("h5py",convert = FALSE)
queries <- readRDS(file.path(gst_fragment_dir,"queries.rds"))
metadata <- queries$meta
versions <- unique(metadata$version)
labels <- metadata[version == "historical",label]
classes <- c("all","[1,100)","[100,180)","[180,501)")
methods <- c("unfiltered","map30","map30_unique","map30_ends")
stopifnot(identical(labels,seq_along(labels)-1L))

# 66n3.1  Accumulate each eligible membership, including repeated windows
# A physical interval can represent several sensitivity sets. Its
# genomic count is looked up once then added at every contributing label.
add_to_labels <- function(n,regions) {
    unlist(lapply(regions$membership,function(m) {
        value <- integer(length(labels))
        sums <- rowsum(n[m$index],m$label,reorder = FALSE)
        value[as.integer(rownames(sums))+1L] <- sums[,1]
        value
    }),use.names = FALSE)
}

# 66n3.2  Check midpoints directly at 16 fixed windows on each chromosome
# The midpoint of an even-length fragment is the lower of its middle bases.
# A fragment ending before the left edge cannot reach the interval.
count_one <- function(f,ch,regions) {
    x <- read_fragment_group(f,ch)
    start <- x$start
    length <- x$length
    midpoint <- start + (length-1L) %/% 2L
    stopifnot(!is.unsorted(start),all(length >= 1L & length <= 500L))
    order <- base::order(midpoint,method = "radix")
    q <- regions$coordinates
    limits <- site_bounds(midpoint[order],q$start,q$end)
    original <- regions$membership$historical
    chosen <- as.integer(floor(seq(0,nrow(original)-1,length.out = 16L)))+1L
    probes <- original[chosen]
    hits <- site_bounds(start,pmax(0L,probes$start-501L),probes$end)
    direct <- vapply(seq_len(nrow(probes)),function(i) {
        if (!hits$n[i]) return(0L)
        test <- midpoint[(hits$left[i]+1L):hits$right[i]]
        sum(test >= probes$start[i] & test < probes$end[i])
    },1L)
    probes[, `:=`(chrom = ch,direct = direct,measured = limits$n[index])]
    bad <- probes[direct != measured]
    if (nrow(bad)) { print(bad[1]); stop("Midpoint check failed") }

    # 66n3.3  Split into three length ranges within every counting rule
    # Midpoints count one event. The two mapped ends get their own
    # denominator, without removing endpoint duplicates.
    masks <- list(length > 0L,length < 100L,length >= 100L & length < 180L,length >= 180L)
    counts <- array(0L,c(nrow(metadata),4L,4L))
    denominator <- matrix(0,4L,4L)
    for (j in seq_along(masks)) {
        size <- masks[[j]]
        high <- size & x$mapq >= 30L
        rules <- list(size,high,high & x$unique)
        for (k in seq_along(rules)) {
            include <- rules[[k]]
            total <- c(0L,cumsum(include[order]))
            n <- total[limits$right+1L] - total[limits$left+1L]
            counts[,j,k] <- add_to_labels(n,regions)
            denominator[j,k] <- sum(include)
        }
        left <- start[high]
        right <- sort(start[high]+length[high]-1L,method = "radix")
        ends <- site_bounds(left,q$start,q$end)$n + site_bounds(right,q$start,q$end)$n
        counts[,j,4] <- add_to_labels(ends,regions)
        denominator[j,4] <- 2*sum(high)
    }
    stopifnot(all(counts[,1,] == counts[,2,]+counts[,3,]+counts[,4,]),
             all(denominator[1,] == colSums(denominator[2:4,])))
    list(n = counts,denominator = denominator,probes = probes)
}
# 66n3.4  Combine chromosome totals separately for every physical library
apply_library <- function(id) {
    f <- h5$File(file.path(gst_fragment_dir,paste0(id,".h5")),"r")
    on.exit(f$close())
    report <- readRDS(file.path(gst_fragment_dir,paste0(id,".rds")))$report
    stopifnot(report$track == id,report$inverted == 0L,report$gt500 == 0L,report$zero_tlen == 0L)
    result <- lapply(gst_chromosomes,function(ch) count_one(f,ch,queries$intervals[[ch]]))
    n <- Reduce("+",lapply(result,"[[","n"))
    events <- Reduce("+",lapply(result,"[[","denominator"))
    stopifnot(events[1,1] == report$positive_tlen,events[1,2]+report$low_mapq == events[1,1])
    details <- list()
    for (j in 1:4) for (k in 1:4) {
        details[[paste(j,k)]] <- cbind(metadata,data.table(track = id,span = classes[j],counting = methods[k],
                           n_frags = n[,j,k],total_events = events[j,k]))
    }
    output <- list(counts = rbindlist(details),probes = rbindlist(lapply(result,"[[","probes")))
    saveRDS(output,file.path(gst_fragment_dir,paste0(id,"_counts.rds")))
    cat("Saved",id,events[1,1],"fragments and",events[1,3],"unique high-quality midpoints\n")
}
for (id in catalog$track) {
    apply_library(id)
    invisible(gc(FALSE))
}
