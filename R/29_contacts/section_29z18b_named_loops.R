# 29_contacts/section_29z18b_named_loops.R
# Do both ends of a loop reach named Zic intervals, and does the selected resolution matter?
# Unit    a pair of observed anchors with positive overlap at both ends
# Inputs  41a Minto sheet, 29p02 landmarks, 29z03 P7 regions, 30e lab loop refits
# Outputs 29_contacts/tables/ zic_minto_loops.tsv, zic_lab_loops.tsv, zic_loop_sensitivity.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z18b_named_loops.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_regions.R")
minto <- as.data.table(readRDS("41_development/tables/minto_4_0.rds"))
fields <- c("Loop id","Anchor 1","Anchor 2")
intervals <- rbind(data.table(region=names(centers),start=as.integer(centers),end=as.integer(centers)+1L),
      p7_regions[,.(region,start,end)],data.table(region=c("Zic_baits","PIF1_reporters"),
      start=c(91353294L,90691147L),end=c(91366667L,90695995L)))
fwrite(intervals,file.path(zic_root,"zic_loop_features.tsv"),sep="\t")

# 29z18b.1  Resolve direction and multiplicity in the external loop list ----
# The same loop ID can be reported in both orientations. Drop only
# repeats of the same ID and ordered pair. Keep partial overlaps with
# a named interval but require at least one shared base.
public <- unique(na.omit(minto[,..fields]))
cat(nrow(public),"distinct external records for",uniqueN(public[["Loop id"]]),"loop IDs\n")
for (side in 1:2) {
  text <- public[[paste("Anchor",side)]]
  stopifnot(all(grepl("^[^:]+:[0-9]+-[0-9]+$",text)))
  bounds <- tstrsplit(text,"[:-]")
  columns <- paste0(c("chr","start","end"),side)
  public[,(columns):=list(bounds[[1]],as.integer(bounds[[2]]),as.integer(bounds[[3]]))]
}
label_arm <- function(start,end) {
  overlap <- IRanges::findOverlaps(IRanges::IRanges(start+1L,end),
                                    IRanges::IRanges(intervals$start+1L,intervals$end))
  ix <- data.table(row=S4Vectors::queryHits(overlap),feature=S4Vectors::subjectHits(overlap))
  hits <- ix[order(row,feature),.(labels=paste(intervals$region[feature],collapse=",")),by=row]
  values <- rep("",length(start))
  values[hits$row] <- hits$labels
  values
}
named_loops <- function(d) {
  both <- d[chr1==zic_chr & chr2==zic_chr]
  both[,hits1:=label_arm(start1,end1)]
  both[,hits2:=label_arm(start2,end2)]
  selected <- both[hits1!="" & hits2!=""]
  # A bait can include the promoter neighborhood without crossing
  # an exact gene-level TSS. Keep the alternative start separate.
  selected[,has_Zic_TSS:=grepl("\\bZic[14]\\b",hits1) | grepl("\\bZic[14]\\b",hits2)]
  selected
}
minto_local <- named_loops(public)
print(head(minto_local[,.(hits1,hits2,has_Zic_TSS)]))
fwrite(minto_local,file.path(zic_root,"zic_minto_loops.tsv"),sep="\t")

# 29z18b.2  Rebuild the old and revised lab selections from the 30e refits ----
# A loop identifier is a row number within one release. Use both
# genomic endpoints and the resolution to track membership changes.
# Historical uses the original representative and mask. The next
# comparison fixes only the mask. Finest changes the representative too.
rules <- c("historical","old_choice_bed","finest")
lab <- list()
for (stage in c("P13","adult")) {
  results <- fread(file.path("30_loops/tables",paste0(stage,"_refits.tsv.gz")))
  for (choice in rules) {
    x <- results[rule==choice,.(chr1,start1,end1,chr2,start2,end2,resolution,logFC,logCPM,PValue,FDR,
                   span=start2-start1,significant=FDR<.05,direction,cluster)]
    x[,loop_id:=paste0("loop_",seq_len(.N))]
    chosen <- named_loops(x)
    chosen[,c("age","rule"):=list(stage,choice)]
    lab[[paste(stage,choice)]] <- chosen
  }
}
all_loops <- rbindlist(lab)
print(all_loops[,.(pairs=.N,tss=sum(has_Zic_TSS),significant=sum(significant)),by=.(age,rule)])
historical <- all_loops[rule=="historical",!c("rule","cluster")]
print(all_loops[age=="adult" & (grepl("PeakA",hits1) | grepl("PeakA",hits2)),
                .(rule,cluster,start1,start2,resolution,logFC,FDR,hits1,hits2)])
write_precise(historical,file.path(zic_root,"zic_lab_loops.tsv"))
write_precise(all_loops,file.path(zic_root,"zic_loop_sensitivity.tsv"))
cat("Saved external interactions and lab loop versions in",zic_root,"\n")
