# 22_ubiquitin/section_22c_compartments.R
# Does the interpretation of quiet signal depend on nuclear compartment
# and distance from control acetylation?
# Unit: one 50 bp bin with an adult and P13 normal PC1 quintile.
# Inputs: 22a domain calls, 33a oriented 25 kb control PC1 and control H3K27ac.
# Outputs: tables/labels/chr*_pc.rds, pc_quintiles.tsv.gz and territory by stratum.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22c_compartments.R

library(data.table)
setDTthreads(1L)
source("22_ubiquitin/paired_pc1.R")
source("22_ubiquitin/bin_annotations.R")
source("shared/precision.R")
out <- "22_ubiquitin/tables"
label_dir <- file.path(out,"labels")
ac_file <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
ac <- read_bed(ac_file)
distance_names <- c("in_peak","0-5kb","5-20kb","20-100kb","100-500kb",">500kb")

# 22c.1  Cut both age-specific control scores into quintiles ----
# All autosomal rows in the original paired PC1 release enter this cut,
# including rows marked unclean. Ties belong to the lower quintile.
pc <- paired_compartments(c("chrom","start","end","adult_ctrl","P13_ctrl","clean"))
pc <- pc[chrom %in% mouse_autosomes]
stopifnot(!anyDuplicated(pc,by=c("chrom","start","end")),all(pc$start%%50==0),all(pc$end%%50==0))
boundaries <- list()
for (age in c("adult","P13")) {
  value <- pc[[paste0(age,"_ctrl")]]
  breaks <- as.numeric(quantile(value,seq(0,1,length.out=6),type=7L))
  stopifnot(!anyDuplicated(breaks),all(is.finite(value)))
  pc[, (paste0(age,"_group")) := cut(value,breaks,include.lowest=TRUE,right=TRUE,labels=FALSE)-1L]
  boundaries[[age]] <- data.table(age,index=0:5,boundary=breaks,ties=vapply(breaks,function(x)sum(value==x),integer(1)))
}
print(rbindlist(boundaries))
write_precise(pc,file.path(out,"pc_quintiles.tsv.gz"))
write_precise(rbindlist(boundaries),file.path(out,"pc_thresholds.tsv"))

# 22c.2  Include bins without a PC1 measurement in a separate stratum ----
# This version measures the distance from the center, including the exact
# right boundary at zero. It uses different bins from the 22b analysis.
territory <- list()
for (chr in mouse_autosomes) {
  lab <- readRDS(file.path(label_dir,paste0(chr,".rds")))$lab
  n <- length(lab)
  start <- (seq_len(n)-1L) * 50L
  center <- start + 25L
  intervals <- pc[chrom==chr][order(start)]
  stopifnot(all(head(intervals$end,-1) <= tail(intervals$start,-1)))
  i <- findInterval(start,intervals$start)
  covered <- i > 0L & start < intervals$end[pmax(i,1L)]
  adult_q <- p13_q <- rep(-1L,n)
  adult_q[covered] <- intervals$adult_group[i[covered]]
  p13_q[covered] <- intervals$P13_group[i[covered]]

  peaks <- ac[chrom==chr]
  reduced <- IRanges::reduce(IRanges::IRanges(peaks$start+1L,peaks$end))
  begins <- IRanges::start(reduced)-1L
  ends <- IRanges::end(reduced)
  j <- findInterval(center,begins)
  before <- center - ends[pmax(j,1L)]
  before[j == 0L] <- Inf
  after <- begins[pmin(j+1L,length(begins))] - center
  after[j == length(begins)] <- Inf
  nearest <- pmin(pmax(before,0),after)
  distance <- findInterval(nearest,c(1,5000,20000,100000,500000))
  saveRDS(list(adult=adult_q,P13=p13_q,dist=distance),
          file.path(label_dir,paste0(chr,"_pc.rds")))

  code <- (lab*6L+adult_q+1L)*6L+distance
  counts <- tabulate(code+1L,nbins=8L*6L*6L)
  k <- which(counts>0)-1L
  territory[[chr]] <- data.table(cls=class_names[k%/%36L+1L],pcq=k%/%6L%%6L-1L,
                                 dist=distance_names[k%%6L+1L],bins=counts[k+1L])
  cat(chr,sum(covered),"of",n,"bins with PC1\n")
}
counts <- rbindlist(territory)[,.(bins=sum(bins)),by=.(cls,pcq,dist)]
print(counts[cls=="me3_only" & pcq>=0L, .(bins=sum(bins)),by=pcq])
fwrite(counts,file.path(out,"territory_bins.tsv"),sep="\t")
cat("Saved paired compartment assignments in",label_dir,"\n")
