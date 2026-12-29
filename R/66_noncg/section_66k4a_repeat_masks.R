# 66_noncg/section_66k4a_repeat_masks.R
# Which repeated sequences or tested GST peaks could confound the segment pairs?
# Unit  one half-open mm10 interval, indexed by autosome
# Inputs  laboratory RepeatMasker table and 66e1 GST peak intervals
# Outputs  66_noncg/motifs/{chr}_masks.rds and tables/repeat_classes.tsv
# Working directory  research/R. Rscript 66_noncg/section_66k4a_repeat_masks.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/motifs"
reference <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"emseq-repo/rmsk.txt.gz")
regions <- readRDS("66_noncg/tables/pilot_regions.rds")
autosomes <- paste0("chr",1:19)
cat(reference,digest::digest(file = reference,algo = "sha256"),"\n")

# 66k4a.1  A segment touching any RepeatMasker interval fails noRepeat
# The separate noSimple check uses only two classes. Neither mask
# depends on the direction of a Bap1 response.
calls <- fread(reference,header = FALSE,select = c(6,7,8,12),col.names = c("chr","start","end","class"))
repeats <- calls[chr %in% autosomes]
stopifnot(all(repeats$start < repeats$end))
counts <- repeats[, .N,by = class][order(-N)]
print(counts)
write_precise(counts,"66_noncg/tables/repeat_classes.tsv")
gst <- regions[feature %in% c("GST401","GSTbroad")]
for (ch in autosomes) {
    d <- repeats[chr == ch]
    masks <- list(repeats = d[,.(start,end)],
          simple = d[class %in% c("Simple_repeat","Low_complexity"),.(start,end)],
          peaks = gst[chr == ch,.(start,end)])
    saveRDS(masks,file.path(out,paste0(ch,"_masks.rds")))
    cat("Saved",ch,vapply(masks,nrow,1L),"repeat, simple and GST intervals\n")
}
