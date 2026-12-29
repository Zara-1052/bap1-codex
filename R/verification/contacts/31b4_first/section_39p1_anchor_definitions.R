# 39_trans/section_39p1_anchor_definitions.R
# Which 100 kb bins could have contributed to the H3K27me3 trans network?
# Unit  a published long-loop arm or a ranked full 25 kb signal window
# Inputs  mm10 control BigWigs, historical K27me3 BEDPE and earlier anchor BED
# Outputs  39_trans/tables/{anchor_bins.tsv,anchor_scores.tsv.gz,
#          cis_sources.tsv,initial_anchors.tsv,anchor_counts.tsv}
# Working directory  research/R. Rscript 39_trans/section_39p1_anchor_definitions.R

source("39_trans/maps.R")
bigwig <- reticulate::import("pyBigWig",convert = FALSE)
tracks <- c(adult = "H3K27me3Ctrl.bw",P13 = "P12_H3K27me3_ctrl.bw")
versions <- c(adult = "late",P13 = "early")
resolution <- 100000L
width <- 25000L
fraction <- .005
minimum_gap <- 3000000L

# 39p1.1  Reconstruct the older candidate population from merged arms ----
# Both initial scripts read the same adult BED, including the P13 run.
# Keep this comparison separate from the age-specific revised definition.
first <- fread(file.path(development,"results/cistrans_anchors.bed"),header = FALSE,
               select = 1:4,col.names = c("chrom","start","end","anchor"))
first[, bin := ((start + end) %/% 2L) %/% resolution]
print(head(first))
write_precise(first,file.path(out,"initial_anchors.tsv"))

# 39p1.2  Keep native K27me3 pairs with starts strictly over 3 Mb apart --
# These earlier source pairs predate the refined differential loop
# selection. Retain the excluded pairs to distinguish span and state.
read_cis <- function(age) {
    path <- file.path(paper_reference,"loops/k27me3_loops_bedpe",
                      paste0("all_k27me3_k27me3_",versions[age],".bedpe"))
    d <- fread(path,header = FALSE,select = 1:7,
               col.names = c("c1","s1","e1","c2","s2","e2","loop_id"))
    d[, sep := abs(s2-s1)]
    d[, `:=`(age = age, selected = c1 == c2 & sep > minimum_gap,
             left = ((s1+e1) %/% 2L) %/% resolution,
             right = ((s2+e2) %/% 2L) %/% resolution)]
    d
}
loops <- rbindlist(lapply(names(versions),read_cis))
print(loops[, .N, by = .(age,selected)])
arms <- unique(rbind(loops[selected == TRUE,.(age,chrom = c1,bin = left)],
                     loops[selected == TRUE,.(age,chrom = c2,bin = right)]))
write_precise(loops,file.path(out,"cis_sources.tsv"))

# 39p1.3  Add strong control regions irrespective of prior loop detection -
# The lab requested pyBigWig's default summary over each full chromosome
# grid. It may use zoom levels. Preserve that reader mode and retain every
# tie at the floor of 0.5% of complete windows. An empty window scores zero.
read_scores <- function(stage) {
    file <- file.path(dirname(hic_root),"ref_bigwigs",tracks[stage])
    bw <- bigwig$open(file)
    on.exit(bw$close())
    rows <- lapply(autosomes,function(chrom) {
        n <- as.integer(reticulate::py_to_r(bw$chroms(chrom))) %/% width
        values <- reticulate::py_to_r(bw$stats(chrom,0L,n*width,nBins = n,type = "mean",numpy = TRUE))
        value <- as.numeric(values)
        stopifnot(length(value) == n)
        start <- (seq_len(n)-1L)*width
        data.table(age = stage,chrom,start,end = start+width,bin = start %/% resolution,
                   missing = !is.finite(value),mean_signal = fifelse(is.finite(value),value,0))
    })
    d <- rbindlist(rows)
    n_top <- floor(nrow(d)*fraction)
    threshold <- sort(d$mean_signal,decreasing = TRUE)[n_top]
    d[, `:=`(cutoff = threshold,strong = mean_signal >= threshold)]
    cat(stage,"score threshold",threshold,"selected",sum(d$strong),"of",nrow(d),"windows\n")
    d
}
scores <- rbindlist(lapply(names(versions),read_scores))
top <- unique(scores[strong == TRUE,.(age,chrom,bin)])
write_precise(scores,file.path(out,"anchor_scores.tsv.gz"))

# 39p1.4  Keep the two reasons for admitting each 100 kb bin --------------
anchors <- merge(arms[, .(age,chrom,bin,from_loops = TRUE)],
                 top[, .(age,chrom,bin,from_signal = TRUE)],by = c("age","chrom","bin"),all = TRUE)
anchors[is.na(from_loops),from_loops := FALSE]
anchors[is.na(from_signal),from_signal := FALSE]
anchors[, `:=`(start = bin * resolution,end = (bin+1L) * resolution)]
counts <- anchors[,.(ulr = sum(from_loops), k27_added = sum(!from_loops & from_signal),
                     anchors = .N,both = sum(from_loops & from_signal)),by = .(tp = age)]
print(counts)
write_precise(anchors,file.path(out,"anchor_bins.tsv"))
write_precise(counts,file.path(out,"anchor_counts.tsv"))
cat("Saved all anchor origins in",out,"\n")
