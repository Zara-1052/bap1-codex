# 29_takei/section_29t13a_external_acetylation.R
# How closely does the normal image follow another granule H3K27ac assay?
# Unit    A full 200 kb image region in one Zhao control BigWig.
# Inputs  29t11 regions, 29t02 image medians and 37a Zhao track records.
# Outputs 29_takei/tables/transfer/ external_acetylation.tsv.gz,
#         takei_zhao_sources.tsv and checks at three regions per chromosome.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t13a_external_acetylation.R

suppressPackageStartupMessages({library(data.table); library(GenomicRanges); library(rtracklayer)})
setDTthreads(1L)
source("29_takei/image_regions.R")
out <- transfer
d <- supported_regions("median")[clean_tiles==200L]
metadata <- fread("37_nuclear/tables/external_marks.tsv")
sizes <- fread("04_reference/tables/sequence.tsv")
genome <- setNames(sizes$length,sizes$chrom)
path <- Sys.getenv("NUCLEAR_SOURCES","/data2/codex/work/downloads/nuclear")
days <- c(P10=4L,P14=8L,P20=14L)
stopifnot(all(d$complete),all(d$end-d$start==200000L),all(d$start%%200000L==0L))

# 29t13a.1  Resolve each track at the native 50 bp resolution ----
# Each complete region contains exactly 4,000 steps of equal length.
# Confirm that the entire chromosome is represented without gaps.
# The developmental labels refer to the nominal ages used in 37k3.
one_control <- function(label) {
  filename <- paste0("GSE339012_H3K27ac_IVEd",days[[label]],"_ctrl.bigwig")
  file <- file.path(path,filename)
  source <- metadata[file==filename]
  stopifnot(nrow(source)==1L,sha256(file)==source$sha256)
  track <- BigWigFile(file)
  decoder <- reticulate::import("pyBigWig",convert=FALSE)$open(file)
  on.exit(decoder$close())
  values <- numeric(nrow(d))
  checked <- list()
  for (chr in unique(d$chrom)) {
    n <- genome[chr]
    segments <- rtracklayer::import(track,which=GRanges(chr,IRanges(1L,n)))
    left <- start(segments)-1L
    right <- end(segments)
    stopifnot(seqlengths(track)[chr]==n,all(left==c(0L,head(right,-1L))),tail(right,1L)==n,
              all(left%%50L==0L),all(right>left),all(is.finite(segments$score)))
    signal <- rep(segments$score,ceiling(right/50)-left%/%50L)
    full <- n%/%200000L
    means <- colMeans(matrix(signal[seq_len(full*4000L)],nrow=4000L))
    i <- which(d$chrom==chr)
    values[i] <- means[d$start[i]%/%200000L+1L]

    # Independently request the exact interval mean from the BigWig
    # decoder for the first, central and final measured region.
    selected <- i[c(1L,length(i)%/%2L+1L,length(i))]
    direct <- vapply(selected,function(j) {
      reading <- decoder$stats(chr,as.integer(d$start[j]),as.integer(d$end[j]),type="mean",exact=TRUE)
      reticulate::py_to_r(reading)[[1L]]
    },0)
    stopifnot(all(abs(direct-values[selected])<=1e-8+1e-6*abs(direct)))
    checked[[chr]] <- data.table(stage=label,bin_id=d$bin_id[selected],
                         chrom=chr,direct=direct,from_steps=values[selected])
  }
  tests <- rbindlist(checked)
  stopifnot(min(values)>=0,all(is.finite(values)))
  receipt <- data.table(file=file,stage=label,uri=source$uri,sha256=source$sha256,tests=nrow(tests))
  list(values=values,checks=tests,receipt=receipt)
}

# 29t13a.2  Follow the P20 comparison before adding earlier controls ----
p20 <- one_control("P20")
print(head(p20$checks))
cat("Spearman rho at P20, image versus independent track",
    cor(d$Granule_H3K27ac,p20$values,method="spearman"),"\n")
controls_by_age <- list(P10=one_control("P10"),P14=one_control("P14"),P20=p20)
regional <- d[,.(bin_id)]
for (label in names(controls_by_age)) regional[,(paste0("Zhao_",label)):=controls_by_age[[label]]$values]
write_precise(regional,file.path(out,"external_acetylation.tsv.gz"))
write_precise(rbindlist(lapply(controls_by_age,"[[","checks")),file.path(out,"external_mean_checks.tsv"))
write_precise(rbindlist(lapply(controls_by_age,"[[","receipt")),file.path(out,"takei_zhao_sources.tsv"))
cat("Saved three acetylation measures for",nrow(regional),"regions in",out,"\n")
