# 23_peak_coordinates/section_23co01_full_peak_keys.R
# Which base is omitted when an inclusive workbook peak is read as BED?
# Unit    one reported adult full peak and its class in the workbook and laboratory interval files
# Inputs  31a workbook measurements, 92o3 corrected H2AK119ub labels and adult assay BEDs
# Outputs original and revised endpoints, readout classes and first changed grid bins
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co01_full_peak_keys.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("22_ubiquitin/bin_annotations.R")
source("31_panels/panel_intervals.R")
catalog <- readRDS("31_panels/tables/paper_peaks.rds")$adult
overlay <- "92_provenance/tables/overlay"
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"early-modality/data")
locations <- c(K119ub="PI/adult/K119ub",K27ac="fullpeak/K27ac",K27me3="fullpeak/K27me3")
aliases <- c(K119ub="H2AK119ub",K27ac="H3K27ac",K27me3="H3K27me3")
keys <- c("chrom","start","end")
groups <- c("up","down","invariant")

# 23co01.1  Compare the same recorded interval under two conventions ----
# DiffBind reports the first and last bases, with both endpoints
# included. A half-open BED must begin one base earlier to preserve
# the reported width. Inspect the unmodified files before conversion.
peak <- catalog$K119ub[1L]
print(peak[,.(Peak_Chr,Peak_Start,Peak_End,Fold,FDR)])
cat("Reported width",peak$Peak_End-peak$Peak_Start+1,
    "BED with unchanged start",peak$Peak_End-peak$Peak_Start,"\n")

# 23co01.2  Check all three calls of each mark against its workbook ----
# Keep full-width peaks from the manuscript workbook on autosomes.
# Preserve the 31a exclusion of extra tests outside those workbooks.
pairs <- files <- list()
for (assay in names(locations)) {
  sources <- file.path(root,paste0(locations[[assay]],"_fullpeak_",groups,".bed"))
  files[[assay]] <- data.table(group=groups,path=sources,md5=unname(tools::md5sum(sources)))
  bed <- rbindlist(setNames(lapply(sources,read_bed),groups),idcol="group")
  recorded <- catalog[[assay]][,.(chrom=Peak_Chr,start=as.integer(Peak_Start),end=as.integer(Peak_End),
      source_row,FDR,Fold,call=fcase(sign>0,"up",sign<0,"down",default="invariant"))]
  added <- bed[!recorded,on=keys]
  omitted <- recorded[!bed,on=keys]
  if (nrow(added)+nrow(omitted)) {
    print(head(added))
    print(head(omitted))
    stop("Only use the one-base conversion after establishing the workbook match for ",assay)
  }
  joined <- merge(bed,recorded,by=keys)
  stopifnot(nrow(joined)==nrow(bed),!anyDuplicated(joined,by=keys),all(joined$group==joined$call))
  joined[,mark:=aliases[[assay]]]
  joined[,bed_start:=start-1L]
  joined[,old_width:=end-start]
  joined[,new_width:=end-bed_start]
  joined[,extra_50bp_bin:=bed_start%/%50L!=start%/%50L]
  pairs[[assay]] <- joined
}
checked <- rbindlist(pairs)
print(checked[,.(peaks=.N,bins_extended=sum(extra_50bp_bin)),by=.(mark,group)])
write_precise(checked,file.path(summary_dir,"adult_peak_starts.tsv.gz"))
write_precise(rbindlist(files,idcol="panel"),file.path(summary_dir,"adult_bed_versions.tsv"))

# 23co01.3  Count changed bin labels independently of the peak count ----
# A peak can add one base to a bin already assigned to a nearby peak.
# The final overlay gives priority to gain over loss over invariant.
changes <- fread(file.path(overlay,"shifted_bins.tsv.gz"))
print(head(changes))
print(changes[,.N,by=.(old_overlay,new_overlay,cls)])
cat("Affected 50 bp bins",nrow(changes),"from",checked[mark=="H2AK119ub",sum(extra_50bp_bin)],
    "peaks that added a bin\n")
cat("Saved matched workbook and file keys in",summary_dir,"\n")
