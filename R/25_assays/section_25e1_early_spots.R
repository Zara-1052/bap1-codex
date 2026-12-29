# 25_assays/section_25e1_early_spots.R
# Does the laboratory route support the same H3K27me3 estimates as a
# new public alignment of the first two million spots?
# Unit: a numbered spot in P12 control 1 or mutant 1.
# Inputs: 20a lab BAMs and public registry, 25a masks and Hox coordinates.
# Outputs: tables/routes/ early lab counts, positions and shares.
# Working directory: research/R
# Rscript 25_assays/section_25e1_early_spots.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("20_fragments/mate_table.R")
source("22_ubiquitin/bin_annotations.R")
source("25_assays/spot_pairs.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- file.path(assay_root,"routes")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
mm10 <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
bams <- fread("20_fragments/tables/local_bams.tsv")
early <- bams[sample %in% c("H3K27me3EarlyCtrl1","H3K27me3EarlyMut1")]
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(focus)) early <- early[sample==focus]
n <- 2000000L
masks <- lapply(mouse_autosomes,function(chr)
  readRDS(file.path(assay_root,"masks",paste0(chr,".rds"))))
regions <- fread("25_assays/tables/hox_clusters.tsv")

# 25e1.1  Select by the original read name before applying any quality rule ----
# Both routes were restricted to the same submission prefix, independently
# of where a spot mapped. One sequence can align well in only one route.
# Keep the read-1 identity comparison separate from the two-mate tallies.
for (i in seq_len(nrow(early))) {
  name <- early$sample[i]
  cat(format(Sys.time()),"Selecting",n,"spots in",name,"\n")
  observed <- read_spots(early$bam[i],early$run[i],n,mm10)
  record <- cbind(library=name,lab_read1_q30=nrow(observed$positions),
                  as.data.table(as.list(observed$counts)))
  print(record)
  saveRDS(observed$positions,file.path(out,paste0(name,"_positions.rds")))
  fwrite(record,file.path(out,paste0(name,"_lab.tsv")),sep="\t")

  # 25e1.2  Use the same MAPQ, duplicate and midpoint definitions as 25b ----
  shares <- spot_shares(observed$fragments,regions,masks)
  shares <- cbind(library=name,route="lab_trimmomatic_bt2.4.2",shares)
  print(shares)
  write_precise(shares,file.path(out,paste0(name,"_lab_shares.tsv")))
  rm(observed)
  gc()
}
cat("Saved laboratory read-1 positions and pair summaries in",out,"\n")
