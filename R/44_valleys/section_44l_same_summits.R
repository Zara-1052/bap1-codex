# 44_valleys/section_44l_same_summits.R
# Do activation and H3K27me3 increase at the very same RING1B summits?
# Unit: one early-only summit and one choice of discovery control halves.
# Inputs: 44g state assignments, 44j weights and 46c/k fragment and DNA measurements.
# Outputs: 44_valleys/tables/{chromatin_per_peak.rds,concordance.tsv,k4_atac.tsv}
# Working directory: research/R
# Rscript 44_valleys/section_44l_same_summits.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/peak_fragments.R")
tables <- "44_valleys/tables"
source_dir <- "46_ring_dna"
sites <- readRDS(file.path(source_dir,"tables/properties.rds"))
all_samples <- read.delim(file.path(source_dir,"tables/fragment_counts.tsv"),na.strings="NA")
sets <- summit_comparisons(sites,tables)
unweighted <- Filter(function(z) z$model[1]=="observed",sets)
used <- sort(unique(unlist(lapply(unweighted,function(z) z$x_index+1L))))
samples <- all_samples %>% filter(set=="base",included) %>%
  mutate(count_file=file.path(source_dir,"counts",paste0(sample,".rds")))
print(count(samples,assay,gt))
print(all_samples %>% filter(!included) %>% select(assay,sample,name,gt))
stopifnot(all(samples$unique==samples$short+samples$nucleosomal+samples$long),
          all(samples$proper>=samples$q30 & samples$q30>=samples$unique & samples$unique>0))
data.table::setDTthreads(1L)

# 1. For each summit first compare control and mutant mean CPM. Also
# ask whether every mutant is higher than every control. For enrichment
# use a pseudocount proportional to the width of the two outside arms.
per_peak <- function(signal,assay,width,kind) {
  j <- which(samples$assay==assay)
  current <- matrix(signal[,width,j],nrow=length(used))
  if (kind=="flank") {
    arms <- matrix(signal[,"flank",j],nrow=length(used))
    current <- log2((current+.25)/(arms+.25*windows["flank"]/windows[width]))
  }
  a <- current[,samples$gt[j]=="ctrl",drop=FALSE]
  b <- current[,samples$gt[j]=="mut",drop=FALSE]
  stopifnot(ncol(a)==ncol(b),ncol(a)>0)
  difference <- if (kind=="rate") log2((rowMeans(b)+.25)/(rowMeans(a)+.25)) else rowMeans(b)-rowMeans(a)
  data.frame(change=difference,min_gap=apply(b,1,min)-apply(a,1,max),
             max_gap=apply(b,1,max)-apply(a,1,min))
}
all_changes <- list()
for (filter_name in c("q30","unique")) {
  signal <- peak_rates(samples,sites,used,filter_name)
  for (assay in unique(samples$assay)) for (width in c("core","near")) for (kind in c("rate","flank")) {
    prefix <- paste(filter_name,assay,width,kind,sep="_")
    measurements <- per_peak(signal,assay,width,kind)
    all_changes[[prefix]] <- setNames(measurements,paste(prefix,names(measurements),sep="_"))
  }
}
changes <- bind_cols(unname(all_changes))
print(head(changes[c("unique_H3K4me3_late_near_rate_change","unique_ATAC_late_near_rate_change")]))

# 2. The site group comes from control DNA. Test its response with the
# other adult batch. A summit can recur across the four assignments.
peak_table <- function(z) {
  # Within each split the gain rows precede the comparison rows.
  z <- z[order(z$gain_weight==0,z$x_index), ]
  i <- z$x_index+1L
  columns <- c("panel","chrom","row","center","nearest_name","ctrl_ac","young_ac","ub_direction",
               "ac_direction","atac_direction","me3_direction")
  labels <- sites[i,columns]
  labels$group <- ifelse(z$gain_weight>0,"R_gain","R_below")
  labels$early <- z$early
  labels$late <- z$late
  labels$DNA <- sites[[paste0("core_adult_total_B",3L-z$late[1],"_d")]][i]
  bind_cols(labels,changes[match(i,used), ])
}
peaks <- bind_rows(lapply(unweighted,peak_table))
saveRDS(peaks,file.path(tables,"chromatin_per_peak.rds"))

# 3. A sign larger than 1e-6 counts in the original co-occurrence
# summaries. Keep the unthresholded values for the >0 test in 45u.
groups <- split(peaks,paste(peaks$group,peaks$early,peaks$late))
assays <- c("H3K27ac_late","H3K27me3_late","ATAC_late","H3K4me3_late","ring","ring_extra")
triples <- pairs <- list()
for (x in groups) for (qc in c("q30","unique")) for (width in c("core","near"))
  for (method in c("rate","flank")) for (field in c("change","min_gap")) {
    tag <- x[1,c("group","early","late")]
    tag <- data.frame(tag,filter=qc,width,kind=method,n=nrow(x))
    positive <- setNames(lapply(assays,function(mark)
      x[[paste(qc,mark,width,method,field,sep="_")]]>1e-6),assays)
    down <- x$DNA< -5
    open <- positive$ATAC_late
    acetyl <- positive$H3K27ac_late
    me3 <- positive$H3K27me3_late
    k4 <- positive$H3K4me3_late
    three <- acetyl & me3 & open
    triples[[length(triples)+1L]] <- data.frame(tag,rule=if (field=="change") "up" else "strict",
      n_down5=sum(down),lapply(positive,sum),ac_me3=sum(acetyl & me3),atac_me3=sum(open & me3),
      all3=sum(three),all3_earlier_ring=sum(three & positive$ring_extra),all3_down5=sum(three & down))
    both <- open & k4
    pairs[[length(pairs)+1L]] <- data.frame(tag,stat=field,K4=sum(k4),ATAC=sum(open),both=sum(both),
          both_DNA_down5=sum(both & down),both_me3=sum(both & me3),both_ac_me3=sum(both & acetyl & me3))
  }
joint <- bind_rows(pairs)
print(joint %>% filter(filter=="unique",width=="near",kind=="rate",stat=="change"))
data.table::fwrite(bind_rows(triples),file.path(tables,"concordance.tsv"),sep="\t")
data.table::fwrite(joint,file.path(tables,"k4_atac.tsv"),sep="\t")
cat(nrow(peaks),"summit assignments retained in",tables,"\n")
