# 29_chromhmm/section_29ch05_peak_sources.R
# Which independent peak calls can help identify the four states?
# Unit    one original consensus, single-replicate or full-width DiffBind peak
# Inputs  30 BEDs from P12, P94 or the Bap1 colony and 31a workbook calls
# Outputs all original peaks, DiffBind signs, excluded contigs and source identities
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch05_peak_sources.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("31_panels/panel_intervals.R")
consensus <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus"
public <- "/data2/rs_256/hic/cool/mariner_hi-c/peaks"
chromosomes <- fread(file.path(out,"chromosomes.tsv"))$chrom
paper <- readRDS("31_panels/tables/paper_peaks.rds")
dest <- file.path(out,"peaks")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
marks <- c(K119ub="H2AK119ub",K27ac="H3K27ac",K27me3="H3K27me3",ATAC="ATAC")

# 29ch05.1  Distinguish external cerebellum from Bap1 controls ----
# A WT file is one replicate. The Bap1 control and mutant files are
# consensus calls. The two H3K9ac and H3K9me3 libraries are separate.
wt <- data.table(stage=rep(c("P94","P12"),each=6L),
    mark=c("H3K27ac","H3K27me3","H3K4me1","H3K4me3","H3K9ac","H3K9ac",
           "H3K27ac","H3K27me3","H3K4me1","H3K4me3","H3K9me3","H3K9me3"),
    replicate=rep(c(2L,1L,1L,2L,1L,2L),2L))
wt[,age:=paste0(fifelse(stage=="P94","Late","Early"),replicate)]
wt[,peakset:=paste0("WT_",stage,"_",mark,"(",age,")")]
wt[,path:=file.path(public,fifelse(startsWith(mark,"H3K9"),"h3k9","beds"),
        paste0(mark,"Cerebellum",age,".bed"))]
wt[,group:="WT"]
adult <- CJ(assay=c("K119ub","K27ac","K27me3","K4me3","ATAC","Ring1B"),
            group=c("ctrl","mut"),sorted=FALSE)
adult[,stage:="adult"]
young <- adult[assay %in% c("K119ub","K27ac","K27me3")]
young[,stage:="P12"]
colony <- rbind(adult,young)
colony[,mark:=c(marks,K4me3="H3K4me3",Ring1B="RING1B")[assay]]
colony[,peakset:=paste(fifelse(stage=="adult","Bap1ad","Bap1P12"),group,mark,sep="_")]
colony[,path:=file.path(consensus,fifelse(stage=="adult","Epi","P12"),
  fifelse(assay=="Ring1B",paste0("adult_",group,"_Ring1B.bed"),
          paste0(fifelse(stage=="P12","P12_",""),assay,"_",group,".bed")))]
catalog <- rbindlist(list(wt,colony),fill=TRUE)
stopifnot(!anyDuplicated(catalog$peakset),!anyNA(catalog$mark))
bad <- catalog[!file.exists(path)]
if (nrow(bad)) {
  print(bad)
  stop("Peak inputs missing")
}
catalog[,md5:=unname(tools::md5sum(path))]
write_precise(catalog,file.path(dest,"sources.tsv"))

# 29ch05.2  Keep each source row before selecting chromosomes ----
# Input coordinates are already BED. A position outside autosomes
# and X cannot contribute to the state comparisons below.
read_peaks <- function(path) {
  d <- fread(path,header=FALSE,sep="\t",select=1:3,col.names=bed_key)
  if (any(d$end<=d$start) || anyNA(d)) {
    print(head(d[is.na(start) | is.na(end) | end<=start]))
    stop(path)
  }
  d[,source_row:=.I]
  d[,included:=chrom %in% chromosomes]
  d
}
direct <- setNames(lapply(catalog$path,read_peaks),catalog$peakset)
all_peaks <- rbindlist(direct,idcol="peakset")
print(all_peaks[,.(peaks=.N,excluded=sum(!included)),by=peakset])
write_precise(all_peaks,file.path(dest,"source_rows.tsv.gz"))

# 29ch05.3  Recreate the seven four-column full-peak lists ----
# 31a assigned positive Fold to mutant gain at FDR below 0.05.
# Keep every reported autosomal peak, including subthreshold tests.
# Subtract one from each inclusive start to get the half-open span.
full <- list()
for (stage in c("adult","P12")) {
  for (assay in names(paper[[stage]])) {
    d <- peak_regions(paper[[stage]][[assay]],"full")
    d[,class:=fcase(up,"up",down,"down",default="below_cutoff")]
    setorder(d,chrom,start,end)
    name <- paste("DB",stage,marks[[assay]],sep="_")
    full[[name]] <- d[,.(chrom,start,end,source_row,class)]
  }
}
diffbind <- rbindlist(full,idcol="peakset")
print(diffbind[,.N,by=.(peakset,class)])
write_precise(diffbind,file.path(dest,"diffbind.tsv.gz"))
cat("Saved source peaks and selection records in",dest,"\n")
