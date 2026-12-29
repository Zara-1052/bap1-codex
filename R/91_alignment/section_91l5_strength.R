# 91_alignment/section_91l5_strength.R
# Are the added peaks clustered near the broad significance cutoff?
# Unit  laboratory peak or independent MACS2 call on one filtered library
# Inputs  laboratory broad peaks and duplicate summaries, 91l2 and 91l3 calls
# Outputs  91_alignment/tables/{lab_broad,lab_redundancy,depth_strength}.tsv
# Working directory  research/R. Rscript 91_alignment/section_91l5_strength.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "91_alignment/tables"
root <- file.path(out,"recall")
lab <- "/data/rs_256/workdir"
ring <- "/data2/rs_256/workdir/aligned.aug10/logs"
sheets <- "/data2/rs_256/workdir/DPA/samplesheets"
library <- fread(file.path(sheets,"MeCP2_adult_Fall2025.csv"))[SampleID %in% c("S1ctrl1","S2mut1")]

# 91l5.1  Confirm peak format before interpreting q values ------------------
# The ninth broadPeak column contains the negative base-ten log of q.
# The reported masses below two correspond to q greater than .01.
lab_peaks <- rbindlist(lapply(library$Peaks,function(path) {
    p <- fread(path,header=FALSE)
    data.table(file=basename(path),columns=ncol(p),peaks=nrow(p),
          primary=sum(grepl("^chr([0-9]+|X|Y)$",p$V1)),minimum=min(p$V9),weak=mean(p$V9<2))
}))
print(lab_peaks)
write_precise(lab_peaks,file.path(out,"lab_broad.tsv"))

# These older MACS2 logs used built-in duplicate handling. Keep the
# reported rate apart from the explicit coordinate and markdup definitions.
files <- c(list.files(ring,"^sorted_260810_index_.*_RING1B_.*_aligned_reads[.]dedup[.]macs2$",full.names=TRUE),
    list.files(file.path(lab,"aligned.aug10/logs"),"^250917_index_[12]_.*GST-MeCP2.*[.]broad[.]dedup[.]macs2$",full.names=TRUE))
redundancy <- rbindlist(lapply(files,function(f) {
    line <- grep("Redundant rate of treatment:",readLines(f,warn=FALSE),value=TRUE)
    stopifnot(length(line)==1L)
    data.table(file=basename(f),rate=as.numeric(trimws(sub(".*treatment: ","",line))))
}))
print(redundancy)
write_precise(redundancy,file.path(out,"lab_redundancy.tsv"))

# 91l5.2  Keep background, amount of sequence and score mass together ------
# The depth checks use d truncated to the integer in the MACS2 XLS.
# Weak scores are counted on every contig. The main interval count
# excludes chrM and unplaced chromosomes.
names <- list.files(root,"[.]rds$",full.names=TRUE)
records <- rbindlist(lapply(names,function(f) {
    if (grepl("_SEACR[.]rds$",f)) return(NULL)
    readRDS(f)$summary
}))
records[,weak_fraction:=weak_q/all_lines]
setorder(records,format,mode,-fragments)
print(records[mode=="macs2broad",.(tag,fragments,d,lambda_bg,peaks,weak_q)])
write_precise(records,file.path(out,"depth_strength.tsv"))
cat("Saved laboratory peak controls and",nrow(records),"new MACS2 summaries in",out,"\n")
