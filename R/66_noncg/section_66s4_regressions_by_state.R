# 66_noncg/section_66s4_regressions_by_state.R
# Do the same chromatin features help in every GST peak class?
# Unit  one GST interval classified by TxDb distance and five ChIP peak sets
# Inputs  66s1–2 GST change model, adult BED files and mm10 knownGene
# Outputs  66_noncg/tables/legacy62/{state_labels.tsv.gz,states.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66s4_regressions_by_state.R

suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
source("shared/precision.R")
setDTthreads(1L)
folder <- "66_noncg/tables/legacy62"
lab <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/peaks/beds")
beds <- c(ac = "H3K27acCerebellumLate2.bed", me3 = "H3K27me3CerebellumLate1.bed",
          k41 = "H3K4me1CerebellumLate1.bed", k43 = "H3K4me3CerebellumLate2.bed",
          bivalent = "Bivalent_Cerebellum_Late.bed")
terms <- readRDS(file.path(folder,"peaks.rds"))$models$change
peaks <- readRDS(file.path(folder,"model_inputs.rds"))

# 66s4.1  Use 66q4's priority in the whole set of tested GST intervals
# The previous comparison selected gains. This assignment precedes any
# eligibility filter and counts all retained promoters, peaks and genes.
query <- GRanges(peaks$Chr,IRanges(peaks$Start,peaks$End))
tss <- promoters(TxDb.Mmusculus.UCSC.mm10.knownGene,upstream = 0L,downstream = 1L)
nearest_hit <- distanceToNearest(query,tss,ignore.strand = TRUE)
gap <- rep(NA_integer_,length(query))
gap[queryHits(nearest_hit)] <- mcols(nearest_hit)$distance
near <- is.finite(gap) & gap <= 2000L
states <- function(shift) {
    calls <- lapply(beds,function(path) {
        x <- fread(file.path(lab,path),header = FALSE, select = 1:3)
        countOverlaps(query,GRanges(x$V1,IRanges(x$V2 + shift,x$V3))) > 0L
    })
    d <- as.data.table(calls)
    d[, chromatin_state := fcase(near & k43 & !me3, "Active_Promoter",
          near & me3 & !ac, "Repressed_Promoter", bivalent, "Bivalent_Promoter",
          !near & me3, "Polycomb", !near & ac, "Active_Enhancer",
          !near & k41 & !ac & !me3, "Poised_Enhancer", default = "Unmarked")]
    d
}
original <- states(0L)
bed <- states(1L)
setnames(bed, paste0(names(bed),"_bed"))
labels <- cbind(peaks[,.(Chr,Start,End,change_valid,distance_to_tss = gap)],original,bed)
print(labels[,.(all = .N, measured = sum(change_valid), shifted = sum(chromatin_state != chromatin_state_bed)),
             by = chromatin_state])
write_precise(labels,file.path(folder,"state_labels.tsv.gz"))

# 66s4.2  Compare a one-predictor and a nine-predictor model in each state
# The historical CG-only model omits 5hmCG. Show the matching two-CG
# control to separate its contribution from the seven other measurements.
by_state <- function(status) {
    eligible <- names(which(table(status) >= 50L))
    results <- lapply(eligible,function(label) {
        x <- peaks[status == label & change_valid]
        if (nrow(x) < 30L) return(NULL)
        mc <- lm(Fold ~ cg_mc_log2fc,data = x)
        cg <- lm(Fold ~ cg_mc_log2fc + cg_hmc_log2fc,data = x)
        combined <- lm(reformulate(terms$full,"Fold"),data = x)
        a <- summary(mc)$r.squared
        b <- summary(combined)$r.squared
        c <- summary(cg)$r.squared
        data.table(chromatin_state = label,n = nrow(x),r2_cg_only = a,r2_full = b,
                   r2_gain = b - a,r2_both_CG = c,r2_gain_over_both = b - c)
    })
    rbindlist(results)
}
fitted <- rbindlist(list(laboratory = by_state(labels$chromatin_state),bed = by_state(labels$chromatin_state_bed)),
                     idcol = "coordinates")
print(fitted)
write_precise(fitted,file.path(folder,"states.tsv"))
cat("Saved both chromatin assignments and separate state fits under",folder,"\n")
