# 29_k36/section_29k08_paired_positions.R
# How often do H3K36me2 and H3K36me3 nominations for a gene refer to the same interval?
# Unit    each historical gene and its zero, one or two uniquely identified peak nominations
# Inputs  29k06 assignments and raw summit coordinates from 29k04
# Outputs 29_k36/tables/legacy/ old_profile.tsv.gz, old_pairs.tsv.gz and separation summaries
# From research/R in mariner_env run
# Rscript 29_k36/section_29k08_paired_positions.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
out <- "29_k36/tables/legacy"
paths <- fread(file.path(out,"old_paths.tsv"))
genes <- readRDS(file.path(out,"assigned_markers.rds"))
nominated <- fread(file.path(out,"nominated_peaks.tsv.gz"))
raw_fields <- c("seqnames","start","end","Fold","FDR")

# 29k08.1  Recover the archived peaks by a score and FDR pair ----
# Match both numbers at nine significant digits, and drop every
# ambiguous key before looking up a gene. The separate source-row
# nomination in 29k04 provides an independent localization.
score_key <- function(fold,fdr) paste(sprintf("%.9g",fold),sprintf("%.9g",fdr),sep="|")
diagnostic <- list()
for (label in c("me2","me3")) {
  peaks <- as.data.table(tsv_decimal(paths[key==label,path],raw_fields))
  peaks[,source_row:=.I]
  if (label=="me2") peaks <- peaks[FDR<.05]
  peaks[,pair:=score_key(Fold,FDR)]
  overlap <- duplicated(peaks$pair) | duplicated(peaks$pair,fromLast=TRUE)
  unique_peaks <- peaks[!overlap]
  key <- score_key(genes[[paste0(label,"_fold")]],genes[[paste0(label,"_fdr")]])
  ids <- match(key,unique_peaks$pair)
  matched <- unique_peaks[ids]
  claim <- nominated[mark==label]
  chosen <- claim$source_row[match(genes$gene,claim$gene)]
  disagree <- xor(is.na(chosen),is.na(ids)) | (!is.na(chosen) & chosen!=matched$source_row)
  if (any(disagree)) {
    print(head(data.table(gene=genes$gene,chosen,by_key=matched$source_row)[disagree]))
    stop("Two nomination routes differ for ",label)
  }
  diagnostic[[label]] <- data.table(mark=label,peak_rows=nrow(peaks),ambiguous=sum(overlap),
              eligible=sum(!is.na(chosen)),located=sum(!is.na(ids)),changed=sum(disagree))
  genes[,(paste0(label,"_",raw_fields)):=matched[,raw_fields,with=FALSE]]
  # The source used a closed interval for each one-based summit and
  # an existing BED-like gene span. This is its inside-gene test.
  inside <- !is.na(ids) & matched$seqnames==genes$chr & matched$end>genes$start & matched$start-1L<=genes$end
  genes[,(paste0(label,"_inside")):=inside]
}
print(rbindlist(diagnostic))
fwrite(rbindlist(diagnostic),file.path(out,"location_check.tsv"),sep="\t")
write_precise(genes,file.path(out,"old_profile.tsv.gz"))

# 29k08.2  Measure physical separation in base pairs ----
# One gene with both observations need not have a shared peak.
# Record the actual closed intervals for every such gene.
both <- genes[!is.na(me2_Fold) & !is.na(me3_Fold)]
both[,midpoint_separation:=fifelse(me2_seqnames==me3_seqnames,
       abs(me2_start+me2_end-me3_start-me3_end)/2,NA_real_)]
both[,same_interval_overlap:=me2_seqnames==me3_seqnames & me2_start<=me3_end & me3_start<=me2_end]
print(both[,.(n=.N,same_chromosome=sum(me2_seqnames==me3_seqnames),
             overlapping=sum(same_interval_overlap),both_inside=sum(me2_inside & me3_inside))])
print(quantile(both$midpoint_separation,c(.1,.25,.5,.75,.9,.99),na.rm=TRUE))
fields <- c("gene","chr","start","end",paste0("me2_",c(raw_fields,"inside")),
          paste0("me3_",c(raw_fields,"inside")),"midpoint_separation","same_interval_overlap")
write_precise(both[,..fields],file.path(out,"old_pairs.tsv.gz"))
# A half-open gene end would reject a peak starting at exactly that
# endpoint. Keep this alternative boundary check separate.
edge <- genes[,.(gene,me2_inside,me3_inside,
       me2_bed=me2_inside & (me2_start-1L<end),me3_bed=me3_inside & (me3_start-1L<end))]
print(edge[,.(me2_changes=sum(me2_inside!=me2_bed),me3_changes=sum(me3_inside!=me3_bed))])
write_precise(edge,file.path(out,"inside_gene.tsv.gz"))
cat("Saved individual source coordinates and paired windows under",out,"\n")
