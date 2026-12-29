# 29_k36/section_29k04_peak_assignments.R
# Did the older H3K36me2 and H3K36me3 gene summaries cover equivalent peak sets?
# Unit    one peak, its annotated gene symbol and its distance from a TSS
# Inputs  older laboratory K36 peak releases, raw me2 and annotated me3, UCSC mm10 knownGene
# Outputs 29_k36/tables/legacy/ source identities, full assignment records, size checks and nominated peaks
# From research/R in mariner_env run
# Rscript 29_k36/section_29k04_peak_assignments.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_k36/tables/legacy"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
base <- file.path(mariner,"biomodal/downstream")
tables <- file.path(base,"plots/visualizations/tables")
scripts <- file.path(base,"scripts/viz_sections")
lab <- Sys.getenv("LAB_2","/data2/rs_256")
sources <- c(profile="h3k36_combined_gene_profile.tsv",correlations="h3k36_expanded_correlations.tsv",
   logistic="extended_logistic_regression_6mark.tsv",me2gene="h3k36me2_gene_level_summary.tsv",
   me3gene="h3k36me3_gene_level_summary.tsv",multi="diffbind_gene_level_all_marks.tsv",
   boundary="h3k36me2_k27me3_boundary_analysis.tsv",attribution="dnmt3a_vs_dnmt3b_pathway_attribution.tsv")
paths <- setNames(file.path(tables,sources),names(sources))
paths <- c(paths,me2=file.path(base,"peaks/03_2026_H3K36me2 files",
               "260221_H3K36me2_macs2_narrow_diffbind_withsummits_results copy.txt"),
   me3=file.path(base,"peaks/03_2026_H3K36me3 files/260221_seacr_stringent_summits_diffbind_results.txt"),
   test_me2=file.path(lab,"workdir/DPA/H3K36me2/260221_H3K36me2_summits/260221_H3K36me2_summits_diffbind_results.txt"),
   me3_reference=file.path(mariner,"peaks/beds/H3K27me3CerebellumLate1.bed"),
   old_doc=file.path(base,"docs/results/section_38_41_h3k36_dnmt_discrimination.md"),
   old_note=file.path(base,"peaks/k36me2-3-results.md"),config=file.path(scripts,"_shared_config.R"))
for (i in 38:41) {
  script <- list.files(scripts,pattern=paste0("^section_",i,"_.*[.]R$"),full.names=TRUE)
  stopifnot(length(script)==1L)
  paths[paste0("section",i)] <- script
}
source_list <- data.table(label=names(paths),path=paths,sha256=fingerprint(paths),bytes=file.size(paths))
setnames(source_list,"label","key")
stopifnot(uniqueN(source_list[key %in% c("me2","test_me2"),sha256])==1L)
write_precise(source_list,file.path(out,"old_paths.tsv"))

# 29k04.1  Check the original interval widths and sign conventions ----
# A merged summit region can exceed 401 bp. The first historical
# replay assumed a fixed width and stopped at the first exception.
fields <- c("seqnames","start","end","width","Conc","Conc_ctrl","Conc_mut","Fold","FDR")
me2 <- fread(paths["me2"],select=fields,na.strings=c("","NA"))
me3 <- fread(paths["me3"],select=c(fields,"SYMBOL","distanceToTSS"),na.strings=c("","NA"))
for (d in list(me2,me3)) {
  d[,source_row:=.I]
  stopifnot(all(d$width==d$end-d$start+1L),all(d$width>0L))
}
size <- function(d) d[,.(n=.N,mean_width=mean(width),sd=sd(width),min=min(width),
   median=median(width),max=max(width),wide=sum(width!=401L),sig=sum(FDR<.05),
   inconsistent=sum((Conc_mut-Conc_ctrl)*Fold<=0 & FDR<.05))]
checks <- rbindlist(list(me2=size(me2),me3=size(me3)),idcol="mark")
print(checks)
print(head(me2[width!=401L]))
write_precise(checks,file.path(out,"peak_sizes.tsv"))

# 29k04.2  Annotate only significant H3K36me2 peaks in the old protocol ----
# The DiffBind input uses one-based, closed intervals. H3K36me3
# already has a gene assignment and no FDR selection at this stage.
significant <- me2[FDR<.05]
loci <- GenomicRanges::GRanges(significant$seqnames,
         IRanges::IRanges(significant$start,significant$end),source_row=significant$source_row,
         Fold=significant$Fold,FDR=significant$FDR,Conc=significant$Conc)
transcripts <- TxDb.Mmusculus.UCSC.mm10.knownGene::TxDb.Mmusculus.UCSC.mm10.knownGene
annotation <- ChIPseeker::annotatePeak(loci,TxDb=transcripts,annoDb="org.Mm.eg.db",level="gene")
assigned <- as.data.table(as.data.frame(annotation))
stopifnot(all(assigned$start==me2$start[assigned$source_row]),all(assigned$end==me2$end[assigned$source_row]))
print(head(assigned[,.(source_row,SYMBOL,distanceToTSS,Fold,FDR)]))
cat("Missing or unassigned me2 peaks",sum(!significant$source_row %in% assigned$source_row),
    "missing me2 symbols",sum(is.na(assigned$SYMBOL)),"missing me3 symbols",sum(is.na(me3$SYMBOL)),"\n")
saveRDS(assigned,file.path(out,"me2_annotation.rds"))

# 29k04.3  Nominate one summit per symbol, resolving ties in source order ----
# Preserve multiplicity and equal-distance counts. The two mark
# summaries may now refer to widely separated genomic positions.
closest <- function(d) {
  d[!is.na(SYMBOL) & SYMBOL!="",{
    distance <- abs(distanceToTSS)
    i <- which.min(distance)
    .(source_row=source_row[i],fold=Fold[i],fdr=FDR[i],n_peaks=.N,distance=distanceToTSS[i],
      ties=sum(distance==distance[i]))
  },by=.(gene=SYMBOL)]
}
nominated <- rbindlist(list(me2=closest(assigned),me3=closest(me3)),idcol="mark")
print(nominated[,.(genes=.N,tied=sum(ties>1L),significant=sum(fdr<.05)),by=mark])
write_precise(nominated,file.path(out,"nominated_peaks.tsv.gz"))
for (package in c("TxDb.Mmusculus.UCSC.mm10.knownGene","org.Mm.eg.db","ChIPseeker"))
  cat(package,as.character(packageVersion(package)),"\n")
cat("Saved all source records and gene nominations under",out,"\n")
