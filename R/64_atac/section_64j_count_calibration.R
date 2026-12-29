# 64_atac/section_64j_count_calibration.R
# Is the apparent twofold shift compatible with counting both overlapping mates?
# Unit    One full-width peak and biological library, stratified by reported interval width.
# Inputs  64b full report, 64a mapped counts and 64g direct read and proper-pair assignment.
# Outputs 64_atac/tables/{width_draws,v2_sample_counts,v2_sample_counts_conc,width_offsets}.tsv.
# From research/R in mariner_env run   Rscript 64_atac/section_64j_count_calibration.R

source("shared/precision.R")
source("shared/formats.R")
out <- "64_atac/tables"
full <- readRDS(file.path(out,"reports.rds"))$full
index <- read.delim(file.path(out,"idxstats_mapped.tsv"))
counts <- readRDS(file.path(out,"alignment_matrices.rds"))
limits <- c(0L,150L,300L,600L,1200L,1000000000L)
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(20261219L)
data.table::setDTthreads(1L)
stopifnot(identical(rownames(counts$reads),paste0("r",full$rid)),identical(colnames(counts$reads),index$library))

# 1. Recover the exact NumPy draw sequence separately within
# each width class. Preserve the zero-based input row and each draw.
eligible <- subset(full,!Peak_Chr %in% c("chrX","chrY"))
eligible$category <- findInterval(eligible$width,limits)
selected <- lapply(seq_len(length(limits)-1L),function(i) {
  available <- which(eligible$category==i)
  n <- min(150L,length(available))
  j <- as.integer(array_from_file(rng$choice(as.integer(length(available)),size=n,replace=FALSE)))+1L
  data.frame(index=available[j],group=i,draw=seq_along(j),sampled_row=j-1L,pool=length(available),
             label=sprintf("[%d, %d)",limits[i],limits[i+1L]))
})
draws <- do.call(rbind,selected)
d <- eligible[draws$index,]
draws$rid <- d$rid
print(table(draws$label))
write_precise(draws,file.path(out,"width_draws.tsv"))

# 2. All qualifying alignments, only proper alignments, or one
# proper template per region. This last denominator excludes
# singletons, unlike the broader featureCounts -p comparison.
key <- paste0("r",d$rid)
matrices <- list(reads=counts$reads[key,],reads_pp=counts$proper_reads[key,],frags=counts$proper_frags[key,])
support <- data.frame(lib=rep(index$library,each=nrow(d)),rid=rep(d$rid,nrow(index)),
    reads=as.vector(matrices$reads),reads_pp=as.vector(matrices$reads_pp),frags=as.vector(matrices$frags))
write_precise(support,file.path(out,"v2_sample_counts.tsv"))

# 3. For the DiffBind concentration, first scale each library to
# the arithmetic mean number of mapped reads. Take log2 only
# after averaging the normalized counts across biological samples.
size <- index$mapped/mean(index$mapped)
measurements <- data.frame(rid=d$rid,width=d$width,wbin=draws$label,Conc=d$Conc,
                           Conc_ctrl=d$Conc_ctrl,Conc_mut=d$Conc_mut)
for (mode in names(matrices)) {
  normalized <- sweep(matrices[[mode]],2,size,"/")
  concentration <- log2(rowMeans(normalized))
  measurements[[paste0("conc_",mode)]] <- concentration
  measurements[[paste0("concc_",mode)]] <- log2(rowMeans(normalized[,1:6]))
  measurements[[paste0("concm_",mode)]] <- log2(rowMeans(normalized[,7:12]))
  measurements[[paste0("off_",mode)]] <- d$Conc-concentration
}
write_precise(measurements,file.path(out,"v2_sample_counts_conc.tsv"))

# 4. If mates are counted independently, the offset should depend
# on how often both mates fit in a peak. The ratio can exceed two
# because only proper pairs enter its denominator.
cols <- grep("^off_",names(measurements))
valid <- measurements$Conc>3 & rowSums(!is.finite(as.matrix(measurements[cols])))==0
ratio <- rowSums(matrices$reads)/rowSums(matrices$frags)
measurements$ratio <- ratio
measurements$eligible <- valid
summaries <- lapply(c("all",unique(measurements$wbin)),function(group) {
  x <- measurements[valid & (group=="all" | measurements$wbin==group),]
  with(x,data.frame(group,n=nrow(x),reads=median(off_reads),proper=median(off_reads_pp),
    fragments=median(off_frags),ratio=median(ratio),cor_reads=cor(Conc,conc_reads),
    cor_fragments=cor(Conc,conc_frags),ctrl_reads=median(Conc_ctrl-concc_reads),
    ctrl_fragments=median(Conc_ctrl-concc_frags),mut_reads=median(Conc_mut-concm_reads),
    mut_fragments=median(Conc_mut-concm_frags)))
})
summary <- do.call(rbind,summaries)
print(summary)
write_precise(summary,file.path(out,"width_offsets.tsv"))
write_precise(measurements[c("rid","ratio","eligible")],file.path(out,"width_support.tsv"))
cat("Saved",sum(valid),"finite comparisons above concentration 3 in",out,"\n")
