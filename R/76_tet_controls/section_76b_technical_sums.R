# 76_tet_controls/section_76b_technical_sums.R
# How much does estimation change when the molecules and coordinates stay fixed?
# Unit: a measured dyad, summarized over a region or its site occurrences.
# Inputs: 75a matched counts, 01b and 70b DNA levels, 76a groups.
# Outputs: 76_tet_controls/tables/technical_by_chrom.tsv.gz, assay_labels.tsv,
# technical_example.tsv and support/technical_chr*.rds
# Working directory: research/R
# Rscript 76_tet_controls/section_76b_technical_sums.R

suppressPackageStartupMessages(library(dplyr))
source("76_tet_controls/window_weights.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
dest <- file.path(control_root,"support")
dir.create(dest,showWarnings=FALSE)
regions <- technical_panels()
layers <- c("strand","dyad")

# 1. The old tables used the name wt1 for whichever comparator
# occupied the third and fourth slots, even for WT2 alone or pooled
# counts. Separate those four-channel slots from named WT samples.
assays <- data.frame(control=unname(control_names),support=unname(control_support),
    read_labels=c("refOx refBs","refOx refBs","wt1Ox wt1Bs wt2Ox wt2Bs","refOx refBs"),
    source=c("WT1","WT2","Separate WT1 and WT2","WT1 and WT2 summed within assay"))
print(assays)
write_precise(assays,file.path(control_tables,"assay_labels.tsv"))

# 2. Each comparison starts on matched dyads before averaging across
# windows. The strand comparison also insists on matching orientations.
# In R1 only, compare unique and repeated endpoint counts on exactly
# the same support. A missing raw value cannot count as an observed T.
technical_chromosome <- function(chr) {
  windows <- technical_windows(regions,chr)
  data <- measured(chr)
  reference <- profile_data(chr,data)
  ids <- totals <- list()
  for (mode in read_policies) {
    calls <- raw_policy(data,mode)
    for (layer in layers) for (control in names(control_support)) {
      observed <- measurement_choices(data,reference,calls,control,layer)
      if (is.null(observed)) next
      levels <- observed$levels
      if (mode=="r1") levels <- cbind(levels,keep_repeated(observed,data$r1_allpaired,control))
      signals <- cbind(levels,observed$reference,ba_change_h=observed$lab,observed$counts)
      positions <- data$pos[observed$index]
      if (chr=="chr1" && mode=="r1_or_r2" && control=="both" && layer=="dyad") {
        # WT pooling, equal fractions and equal clipped fractions
        # differ when the samples have different coverage or signs.
        example <- which(abs(signals[,"wt_h"]-signals[,"mean_h"])>1e-6 &
                         abs(signals[,"mean_clip"]-signals[,"mean_after_clip"])>1e-6)
        i <- head(example,6L)
        table <- data.frame(chrom=chr,pos=positions[i],signals[i, ,drop=FALSE])
        print(table[c("pos","wt1_h","wt2_h","mean_h","wt_h","mean_clip","mean_after_clip")])
        write_precise(table,file.path(control_tables,"technical_example.tsv"))
      }
      # 3. Compare equal-region and equal-site sums. Keep the number
      # of sites in every queried interval, even when its partner
      # is missing and the anchor drops out of both comparisons.
      score <- grouped_windows(positions,signals,windows)
      labels <- list(chrom=chr,control=control_names[[control]],mode=mode,
                     layer=layer,support=control_support[[control]])
      key <- paste(mode,layer,control)
      totals[[key]] <- data.frame(labels,score$rows)
      ids[[key]] <- list(meta=labels,index=observed$index,counts=score$counts)
    }
  }
  saveRDS(ids,file.path(dest,paste0("technical_",chr,".rds")))
  cat(chr,length(totals),"choices of read and measurement support\n")
  bind_rows(totals)
}
parts <- parallel::mclapply(chromosomes,technical_chromosome,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(parts,is.data.frame,TRUE)
if (any(failed)) stop(chromosomes[which(failed)[1]]," ",parts[which(failed)[1]])
sums <- bind_rows(parts)
print(filter(sums,control=="both",support=="six",mode=="r1_or_r2",group=="pc_late",
       layer=="dyad",chrom=="chr1") %>% select(weight,window,n,elements,tk_h,wt_h,tk_clip,wt_clip))
write_precise(sums,file.path(control_tables,"technical_by_chrom.tsv.gz"))
cat(nrow(sums),"technical summaries in",control_tables,"\n")
