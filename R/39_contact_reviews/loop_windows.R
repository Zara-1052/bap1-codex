# 39_contact_reviews/loop_windows.R
# A loop's two intervals are ordered by coordinate. Its class label is
# ordered by biological priority, independently of that coordinate order.
source("39_contact_reviews/histone_panels.R")
loop_panels <- c("both_PC","both_PC_both_CTCF","both_PC_other_CTCF","both_Enh","both_CTCF_other","all")
loop_keys <- c("chrom","left","right")
loop_classes <- c("Active_Promoter","Bivalent_Promoter","Repressed_Promoter","Polycomb",
                  "Active_Enhancer","Poised_Enhancer","CTCF_Site","Other")
loop_flags <- c(H3K27ac = "ac", H3K27me3 = "me3", H3K4me3 = "k4me3", K119ub = "ub",
                H3K4me1 = "k4me1", CTCF = "ctcf", distance_to_tss = "distance", type = "type")

# Use the full 5, 10 or 25 kb anchor coordinates for the peak and TSS
# assignment. Only then map each midpoint to a 25 kb contact pixel.
classify_review_loops <- function(rows, marks, original) {
    prefix <- if (original) "legacy_" else ""
    stopifnot(!anyDuplicated(marks, by = c("chrom","start","end")), !anyDuplicated(rows$loop_id))
    left <- marks[rows, on = .(chrom = chr1, start = start1, end = end1), which = TRUE]
    right <- marks[rows, on = .(chrom = chr2, start = start2, end = end2), which = TRUE]
    stopifnot(!anyNA(left), !anyNA(right), all(rows$chr1 == rows$chr2), all(rows$start1 < rows$start2))
    rows[, significant := FDR < .05]
    for (name in names(loop_flags)) {
        values <- marks[[paste0(prefix,loop_flags[[name]])]]
        set(rows, j = paste0("anchor1_",name), value = values[left])
        set(rows, j = paste0("anchor2_",name), value = values[right])
    }
    a <- match(rows$anchor1_type,loop_classes)
    b <- match(rows$anchor2_type,loop_classes)
    stopifnot(!anyNA(a),!anyNA(b))
    rows[, loop_type := paste(loop_classes[pmin(a,b)],loop_classes[pmax(a,b)],sep = "-")]
    rows
}

project_loops <- function(rows, grid) {
    rows[, `:=`(chrom = chr1, left = (start1 + end1) %/% 50000L, right = (start2 + end2) %/% 50000L)]
    for (side in c("left","right")) {
        at <- data.table(chrom = rows$chrom, start = rows[[side]] * 25000L)
        i <- grid[at, on = .(chrom,start), which = TRUE]
        if (anyNA(i)) { print(at[which(is.na(i))[1L]]); stop("Unknown 25 kb loop endpoint") }
        for (name in c("valid","hub","ordinary","hub_ring","top10")) {
            set(rows, j = paste(side,name,sep = "_"), value = grid[[name]][i])
        }
    }
    rows[, `:=`(eligible_bases = left_valid & right_valid, separation = right - left,
                  both_PC = anchor1_type == "Polycomb" & anchor2_type == "Polycomb",
                  both_Enh = anchor1_type == "Active_Enhancer" & anchor2_type == "Active_Enhancer")]
    ctcf <- rows$anchor1_CTCF & rows$anchor2_CTCF
    rows[, `:=`(short = separation >= 4 & separation < 40, both_PC_both_CTCF = both_PC & ctcf,
            both_PC_other_CTCF = both_PC & !ctcf, both_CTCF_other = !both_PC & ctcf, all = TRUE)]
    rows
}
