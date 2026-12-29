# 30_loops/section_30f_anchor_states.R
# Where do active, bivalent and Polycomb-rich anchors lie relative to a TSS?
# Unit  one distinct genomic interval among all unmerged loop candidates
# Inputs  30b candidates, WT consensus peaks and UCSC knownGene mouse mm10 TxDb
# Outputs  30_loops/tables/{adult,P13}_anchor_labels.tsv.gz and anchor_changes.tsv
# Working directory  research/R, R_pg environment. Rscript 30_loops/section_30f_anchor_states.R

suppressPackageStartupMessages({
    library(GenomicRanges)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
    library(data.table)
})
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
consensus <- file.path(lab, "workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
peaks <- file.path(lab, "hic/cool/mariner_hi-c/peaks/beds")
output <- "30_loops/tables"
near_bp <- 2000L
candidate_files <- file.path(output, paste0(c("adult", "P13"), "_candidates.tsv.gz"))
adult_marks <- c(ac = file.path(consensus, "Epi/K27ac_ctrl.bed"),
    me3 = file.path(consensus, "Epi/K27me3_ctrl.bed"),
    k4me3 = file.path(consensus, "Epi/K4me3_ctrl.bed"),
    ub = file.path(consensus, "Epi/K119ub_ctrl_v3.bed"),
    ctcf = file.path(consensus, "CTCF.bed"),
    k4me1 = file.path(peaks, "H3K4me1CerebellumLate1.bed"))
# The P13 map uses P12 control marks plus the indicated early K4 datasets.
early_marks <- c(ac = file.path(consensus, "P12/P12_K27ac_ctrl.bed"),
    me3 = file.path(consensus, "P12/P12_K27me3_ctrl.bed"),
    k4me3 = file.path(peaks, "H3K4me3CerebellumEarly2.bed"),
    ub = file.path(consensus, "P12/P12_K119ub_ctrl.bed"),
    ctcf = file.path(consensus, "CTCF.bed"),
    k4me1 = file.path(peaks, "H3K4me1CerebellumEarly1.bed"))

# 30f.1  Collapse repeated appearances at either end of a loop ----------------
get_anchors <- function(d) {
    left <- d[, .(chrom = chr1, start = start1, end = end1)]
    right <- d[, .(chrom = chr2, start = start2, end = end2)]
    unique(rbind(left, right))
}
adult <- get_anchors(fread(candidate_files[1]))
early <- get_anchors(fread(candidate_files[2]))
print(head(adult))
gene_starts <- resize(genes(TxDb.Mmusculus.UCSC.mm10.knownGene), 1L, fix = "start")

# 30f.2  Call overlaps and assign one type by priority -----------------------
# A TSS can be inside an anchor or up to 2 kb from its edge. Resize respects
# gene strand. Score H3K4me3 and H3K27me3 anywhere in the anchor independently.
read_marks <- function(files) {
    regions <- lapply(files, function(file) {
        d <- fread(file, header = FALSE, select = 1:3)
        GRanges(d[[1]], IRanges(d[[2]] + 1L, d[[3]]))
    })
    regions$joint <- GenomicRanges::intersect(regions$k4me3, regions$me3, ignore.strand = TRUE)
    regions
}
label_anchors <- function(arms, regions, use_bed = TRUE) {
    shift <- if (use_bed) 1L else 0L
    query <- GRanges(arms$chrom, IRanges(arms$start + shift, arms$end))
    marks <- as.data.table(lapply(regions, function(gr) overlapsAny(query, gr)))
    closest <- distanceToNearest(query, gene_starts)
    dist <- rep(NA_integer_, length(query))
    dist[queryHits(closest)] <- mcols(closest)$distance
    near <- !is.na(dist) & dist <= near_bp
    marks[, distance := dist]
    marks[, type := fcase(
        k4me3 & !me3 & near, "Active_Promoter",
        k4me3 & me3 & near, "Bivalent_Promoter",
        !k4me3 & me3 & !ac & near, "Repressed_Promoter",
        me3 & !ac & !near, "Polycomb",
        ac & !near, "Active_Enhancer",
        k4me1 & !ac & !me3 & !near, "Poised_Enhancer",
        ctcf, "CTCF_Site", default = "Other")]
    # Earlier labels gave repressed promoters priority and required an
    # actual intersection of the two peak sets for the bivalent category.
    marks[, before_revision := fcase(
        k4me3 & !me3 & near, "Active_Promoter",
        me3 & !ac & near, "Repressed_Promoter",
        joint, "Bivalent_Promoter",
        me3 & !near, "Polycomb",
        ac & !near, "Active_Enhancer",
        k4me1 & !ac & !me3 & !near, "Poised_Enhancer",
        ctcf, "CTCF_Site", default = "Other")]
    marks
}
adult_regions <- read_marks(adult_marks)
corrected_adult <- label_anchors(adult, adult_regions)
lab_adult <- label_anchors(adult, adult_regions, use_bed = FALSE)
print(cbind(adult, corrected_adult)[type == "Bivalent_Promoter" & joint == FALSE][1])
print(table(lab_adult$type, corrected_adult$type))

# 30f.3  Preserve both coordinate conventions and the prior label rule --------
early_regions <- read_marks(early_marks)
corrected_early <- label_anchors(early, early_regions)
lab_early <- label_anchors(early, early_regions, use_bed = FALSE)
combine_labels <- function(anchors, bed, original) {
    setnames(original, paste0("legacy_", names(original)))
    cbind(anchors, bed, original)
}
labels <- list(adult = combine_labels(adult, corrected_adult, lab_adult),
               P13 = combine_labels(early, corrected_early, lab_early))
changes <- list()
for (tp in names(labels)) {
    a <- labels[[tp]]
    changes[[tp]] <- a[, .(age = tp, intervals = .N,
        type_changes = sum(legacy_type != type), ac_changes = sum(legacy_ac != ac),
        ctcf_changes = sum(legacy_ctcf != ctcf), definition_changes = sum(legacy_before_revision != legacy_type))]
    fwrite(a, file.path(output, paste0(tp, "_anchor_labels.tsv.gz")), sep = "\t")
}
print(rbindlist(changes))
fwrite(rbindlist(changes), file.path(output, "anchor_changes.tsv"), sep = "\t")
cat("Saved distinct anchors with all mark flags and labels in", output, "\n")
