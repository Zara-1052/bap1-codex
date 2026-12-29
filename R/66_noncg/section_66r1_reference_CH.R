# 66_noncg/section_66r1_reference_CH.R
# What wild-type CH signal surrounds the original GST gains?
# Unit  one laboratory GST peak in 1-based closed coordinates
# Inputs  66q3 GST signal and residuals, Ecker whole cerebellum and merged evoC tracks
# Outputs  66_noncg/tables/legacy58/{peak_signal.rds,references.tsv,signal.tsv.gz}
# Working directory  research/R. Rscript 66_noncg/section_66r1_reference_CH.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
source("shared/precision.R")
setDTthreads(1L)
folder <- "66_noncg/tables/legacy58"
dir.create(folder, showWarnings = FALSE)
bigwig <- file.path(Sys.getenv("REPOS","/data2/codex/repos"), "sdsc/bigwigs")
paths <- c(ecker_ch = "noncg/250314_ecker_CH.bw", ecker_cg = "noncg/250314_ecker_CG.bw",
    evoc_chg_ctrl = "methylation/merged/CHG_mc_ctrl.bw", evoc_chg_mut = "methylation/merged/CHG_mc_mut.bw",
    evoc_chh_ctrl = "methylation/merged/CHH_mc_ctrl.bw", evoc_chh_mut = "methylation/merged/CHH_mc_mut.bw")
gst <- readRDS("66_noncg/tables/legacy56/measured.rds")

# 66r1.1  Retain the historical grouping but use the re-created GST rows
# A gain without a local 5mCG increase was called a non-CG candidate.
# This group label is independent of the overlapping gene-body DMR.
d <- gst[,.(chr = Chr,start = Start,end = End,mecp2_class,cg_class,Fold,FDR,residual,SYMBOL)]
d[, peak_group := mecp2_class]
d[mecp2_class == "MeCP2 Up", peak_group := fifelse(cg_class == "CG Increase","CG-Concordant","Non-CG Candidate")]
print(d[, .N, by = peak_group])
query <- GRanges(d$chr, IRanges(d$start,d$end))

# 66r1.2  Average over all bases, including gaps in the signal track
# The denominator is the whole peak width. Missing chromosomes stay NA.
# This differs from a mean of fractions over the measured CH sites only.
read_signal <- function(file) {
    values <- rep(NA_real_,nrow(d))
    chromosomes <- seqlevels(rtracklayer::BigWigFile(file))
    for (ch in intersect(unique(d$chr),chromosomes)) {
        rows <- which(d$chr == ch)
        intervals <- rtracklayer::import.bw(file,which = query[rows])
        signal <- GenomicRanges::coverage(intervals,weight = "score")[[ch]]
        values[rows] <- viewMeans(Views(signal,ranges(query[rows])))
    }
    values
}
identities <- list()
for (label in names(paths)) {
    path <- file.path(bigwig,paths[label])
    cat(label,path,"\n")
    values <- read_signal(path)
    d[, (label) := values]
    identities[[label]] <- data.table(label,path,bytes = file.size(path),
            sha256 = digest::digest(file = path,algo = "sha256"),
            missing = sum(is.na(values)), positive = sum(values > 0,na.rm = TRUE))
    print(identities[[label]])
    invisible(gc(FALSE))
}
d[, evoc_chg_mean := (evoc_chg_ctrl + evoc_chg_mut) / 2]
d[, evoc_chh_mean := (evoc_chh_ctrl + evoc_chh_mut) / 2]
print(d[1:3, .(chr,start,end,Fold,residual,ecker_ch,ecker_cg,evoc_chg_mean,evoc_chh_mean)])
saveRDS(d,file.path(folder,"peak_signal.rds"))
# Both earlier handoffs used write.table. Keep these values at the same
# decimal precision because it determines rank ties in subsequent tests.
public <- d[,.(chr,start,end,mecp2_class,peak_group,cg_class,Fold,FDR,residual,ecker_ch,ecker_cg,
               evoc_chg_mean,evoc_chh_mean,SYMBOL)]
write_precise(public,file.path(folder,"signal.tsv.gz"),digits = 15L)
write_precise(rbindlist(identities),file.path(folder,"references.tsv"))
cat("Saved", nrow(d),"independent assay profiles in",folder,"\n")
