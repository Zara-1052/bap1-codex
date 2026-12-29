# 64_atac/section_64n2_tail_balance.R
# Are there more large accessibility gains after removing a common shift?
# Unit    A reported interval and its laboratory log2 fold change.
# Inputs  The two report tables in 64b and the plotted coordinates in 64b2.
# Outputs 64_atac/tables/{centres,histogram,fold_quantiles,selected_tails,tails,heatmap_widths}.tsv.
# From research/R run   Rscript 64_atac/section_64n2_tail_balance.R

source("shared/precision.R")
folder <- "64_atac/tables"
tables <- readRDS(file.path(folder,"reports.rds"))[c("full","summit")]
artifacts <- read.delim(file.path(folder,"artifact_membership.tsv.gz"))
data.table::setDTthreads(1L)

# 1. A constant shift changes how many log2 effects exceed a
# cutoff in one direction. Show the raw median and the median
# among the more accessible half of all regions. Find the mode
# with the 0.02 bins and leftmost tie rule used in the audit.
centres <- bins <- quantiles <- significant <- list()
breaks <- -3+(0:299)*((-3+.02)-(-3))
probabilities <- c(.01,.05,.25,.75,.95,.99)
for (name in names(tables)) {
  d <- tables[[name]]
  f <- d$Fold
  id <- findInterval(f,breaks,rightmost.closed=TRUE)
  counts <- tabulate(id,nbins=length(breaks)-1L)
  mode <- breaks[which.max(counts)]+.01
  bins[[name]] <- data.frame(run=name,left=head(breaks,-1L),right=tail(breaks,-1L),n=counts)
  centres[[name]] <- data.frame(run=name,regions=length(f),median=median(f),mode,
    above_median_conc=median(f[d$Conc>median(d$Conc)]),outside=length(f)-sum(counts))
  centered <- f-median(f)
  quantiles[[name]] <- data.frame(run=name,probability=probabilities,
                        fold=as.numeric(quantile(centered,probabilities,type=7)))
  hit <- d$FDR<.05
  significant[[name]] <- data.frame(run=name,n=sum(hit),raw_gain=mean(f[hit]>0),
    centered_gain=mean(centered[hit]>0),gain_half=sum(centered[hit]>.5),loss_half=sum(centered[hit]< -.5))
}
centre <- do.call(rbind,centres)
print(centre)
write_precise(centre,file.path(folder,"centres.tsv"))
write_precise(do.call(rbind,bins),file.path(folder,"histogram.tsv"))
write_precise(do.call(rbind,quantiles),file.path(folder,"fold_quantiles.tsv"))
write_precise(do.call(rbind,significant),file.path(folder,"selected_tails.tsv"))

# 2. First recenter at the observed median and mode. In the
# full-peak follow-up use the rounded 0.086 and the alternative
# 0.12 to 0.18 offsets suggested by the unshrunk models.
# These comparisons keep the laboratory FDR fixed. A shift in
# reported effects does not refit the model or reverse shrinkage.
tail_test <- function(d,run,rule,offset,threshold) {
  shifted <- d$Fold-offset
  high <- shifted>threshold
  low <- shifted< -threshold
  called <- d$FDR<.05
  data.frame(run,rule,offset,threshold,up=sum(high),down=sum(low),
    up_share=sum(high)/sum(high | low),called_up=sum(called & high),
    called_down=sum(called & low),called_share=sum(called & high)/sum(called & (high | low)))
}
trials <- list()
for (name in names(tables)) {
  values <- centres[[name]]
  alternatives <- c(raw=0,median=values$median,mode=values$mode)
  if (name=="full") alternatives <- c(alternatives,rounded=.086,small=.12,medium=.16,large=.18)
  for (rule in names(alternatives)) for (threshold in c(.5,.75,1,1.5)) {
    label <- paste(name,rule,threshold)
    trials[[label]] <- tail_test(tables[[name]],name,rule,alternatives[[rule]],threshold)
  }
}
tails <- do.call(rbind,trials)
print(subset(tails,threshold==1))
write_precise(tails,file.path(folder,"tails.tsv"))

# 3. More than one summit can be represented in a wide region.
# Because the export copied a closed start unchanged to BED, the
# plotted interval corresponding to an ordinary window is 400 bp.
bed <- artifacts[grepl("/genomewide_plots/ATAC_(up|down)[.]bed$",artifacts$artifact),]
width <- bed$end-bed$start
counts <- aggregate(width,list(artifact=bed$artifact),function(z) c(rows=length(z),wide=sum(z>400),max=max(z)))
widths <- data.frame(artifact=counts$artifact,counts$x)
print(widths)
write_precise(widths,file.path(folder,"heatmap_widths.tsv"))
cat("Saved paired threshold counts, distribution summaries and BED widths in",folder,"\n")
