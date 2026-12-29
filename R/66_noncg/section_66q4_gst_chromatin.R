# 66_noncg/section_66q4_gst_chromatin.R
# How did the earlier GST gain classes differ in chromatin context?
# Unit  one measured GST gain and its distance to the nearest knownGene start
# Inputs  66q3 signals, five adult BED files and the laboratory mm10 TxDb
# Outputs  66_noncg/tables/legacy56/{chromatin_context.tsv.gz,chromatin_summary.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66q4_gst_chromatin.R

suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy56"
lab <- file.path(Sys.getenv("REPOS","/data2/codex/repos"), "mariner_hi-c/peaks/beds")
beds <- c(ac = "H3K27acCerebellumLate2.bed", me3 = "H3K27me3CerebellumLate1.bed",
          k41 = "H3K4me1CerebellumLate1.bed", k43 = "H3K4me3CerebellumLate2.bed",
          bivalent = "Bivalent_Cerebellum_Late.bed")
tss_threshold <- 2000L
peaks <- readRDS(file.path(out,"measured.rds"))

# 66q4.1  Use all knownGene transcript starts as the distance reference ----
# These are distinct from the coding-gene assignments of chapter 33.
d <- peaks[mecp2_class == "MeCP2 Up" & is.finite(cg_mc_log2fc)]
d[, peak_class := fifelse(cg_mc_log2fc > 0,"CG-Concordant","Non-CG Candidate")]
query <- GRanges(d$Chr, IRanges(d$Start,d$End))
starts <- promoters(TxDb.Mmusculus.UCSC.mm10.knownGene, upstream = 0L, downstream = 1L)
match_id <- nearest(query, starts, ignore.strand = TRUE)
available <- !is.na(match_id)
gap <- rep(NA_integer_,length(query))
gap[available] <- distance(query[available], starts[match_id[available]])
d[, `:=`(tss_index = match_id, distance_to_tss = gap)]
print(d[1:3, .(Chr,Start,End,peak_class,distance_to_tss)])

# 66q4.2  Resolve overlapping marks with the laboratory priority order -----
# A gain at the nearest TSS is defined by location and marks. No part of
# this class assignment depends on the earlier gene-body DMR label.
read_class <- function(left_shift) {
    flags <- lapply(beds, function(path) {
        bed <- fread(file.path(lab,path),header = FALSE,select = 1:3)
        mark <- GRanges(bed$V1, IRanges(bed$V2 + left_shift, bed$V3))
        countOverlaps(query, mark, ignore.strand = TRUE) > 0L
    })
    x <- as.data.table(flags)
    near <- is.finite(gap) & gap <= tss_threshold
    x[, chromatin_state := fcase(near & k43 & !me3, "Active_Promoter",
             near & me3 & !ac, "Repressed_Promoter", bivalent, "Bivalent_Promoter",
             !near & me3, "Polycomb", !near & ac, "Active_Enhancer",
             !near & k41 & !ac & !me3, "Poised_Enhancer", default = "Unmarked")]
    x
}
original <- read_class(0L)
converted <- read_class(1L)
print(vapply(names(original), function(field) sum(original[[field]] != converted[[field]]), 1L))
setnames(converted, paste0(names(converted),"_bed"))
joined <- cbind(d[, .(Chr,Start,End,peak_class,tss_index,distance_to_tss)],original,converted)
summarize <- function(label) {
    x <- joined[, .(n = .N), by = .(peak_class, chromatin_state = get(label))]
    x[, pct := 100 * n / sum(n), by = peak_class]
}
results <- rbindlist(list(original = summarize("chromatin_state"), bed = summarize("chromatin_state_bed")),
                     idcol = "coordinates")
print(results[coordinates == "original"])
write_precise(joined,file.path(out,"chromatin_context.tsv.gz"))
write_precise(results,file.path(out,"chromatin_summary.tsv"))
cat("Saved paired BED conventions, labels and counts under",out,"\n")
