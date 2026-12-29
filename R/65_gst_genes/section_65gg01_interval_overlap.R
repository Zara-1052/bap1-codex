# 65_gst_genes/section_65gg01_interval_overlap.R
# Can an adult gene with higher 5mCG meet both a GST gain and a loss?
# Unit    A tested mm10 gene interval with counts of all intersecting GST tests.
# Inputs  65m01 vM25 mC tests, 66q1 GST peaks, two laboratory call BEDs,
#         07b corrected autosomal gene boundaries.
# Outputs 65_gst_genes/tables/{legacy_q_dedup_*,interval_records_*}.tsv.gz,
#         overlap_inputs.rds, overlap_links.rds, overlap_categories.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_genes/section_65gg01_interval_overlap.R

suppressPackageStartupMessages(library(GenomicRanges))
source("65_gst_genes/gene_inputs.R")
mc <- read_gene_tests("mc")
peaks <- gst_input()
gtf <- readRDS("07_regional_counts/tables/adult_genes_keys.rds")
by_gene <- representative(mc)
intervals <- mc[!duplicated(mc[dmr_key]),]
auto <- subset(intervals,chr %in% autosomes)
cat(nrow(mc),"mC rows,",nrow(by_gene),"symbols,",nrow(intervals),"intervals and",
    nrow(auto),"autosomal intervals\n")

# 1. The annotated GST table uses one-based inclusive intervals.
# Check both directional BED lists at their original coordinates.
# Peak membership depends on the sign of mutant minus control Fold.
stopifnot(all(peaks$end-peaks$start+1L==peaks$width),!anyDuplicated(peaks[key]))
up <- with(peaks,FDR<threshold & Fold>0)
down <- with(peaks,FDR<threshold & Fold<0)
peak_set <- function(sign,flag) {
  path <- file.path(chip_dir,"mecp2",paste0("MeCP2_",sign,".bed"))
  file <- read.delim(path,header=FALSE,col.names=key)
  x <- peaks[flag,key]
  mismatch <- setdiff(peak_key(file),peak_key(x))
  if (length(mismatch)) {print(head(mismatch));stop("Unidentified GST call")}
  stopifnot(!anyDuplicated(file),nrow(file)==nrow(x))
  data.frame(direction=sign,file,file_row=seq_len(nrow(file)),
             input_row=match(peak_key(file),peak_key(peaks)))
}
calls <- rbind(peak_set("up",up),peak_set("down",down))
print(table(calls$direction))
write_precise(calls,file.path(gene_out,"GST_peak_lists.tsv.gz"))

# 2. Put the 5mCG and GST measurements on one coordinate system.
# The historical overlap treated even the zero-based DNA start as
# inclusive in GRanges. BED adds one there. Restoring the omitted
# terminal base from 07b is a second, independent change.
i <- match(paste(auto$chr,auto$start,auto$end,auto$gene),
           paste(gtf$chrom,gtf$start,gtf$end,gtf$name))
stopifnot(!anyNA(i),!anyDuplicated(i),all(gtf$zero_based_start[i]==auto$start),
          all(gtf$exclusive_end[i]==auto$end+1L))
gst <- GRanges(peaks$seqnames,IRanges(peaks$start,peaks$end))
link_peaks <- function(d,first,last) {
  genes <- GRanges(d$chr,IRanges(first,last))
  links <- findOverlaps(genes,gst,ignore.strand=TRUE)
  query <- queryHits(links)
  peak <- subjectHits(links)
  classified <- d[c(dmr_key,"dmr_qvalue","mod_difference","direction")]
  classified$up_count <- tabulate(query[up[peak]],nrow(d))
  classified$down_count <- tabulate(query[down[peak]],nrow(d))
  classified$tested_count <- tabulate(query,nrow(d))
  classified$gst_class <- with(classified,
      ifelse(up_count>0 & down_count>0,"both",ifelse(up_count>0,"up_only",
             ifelse(down_count>0,"down_only","neither"))))
  stopifnot(all(classified$tested_count>=classified$up_count+classified$down_count))
  # Preserve the measured key even for restored intervals.
  classified$first_base_1 <- first
  classified$last_base_1 <- last
  list(genes=classified,links=data.frame(query,peak_row=peaks$input_row[peak]))
}
primary <- link_peaks(auto,gtf$zero_based_start[i]+1L,gtf$exclusive_end[i])
first_both <- which(primary$genes$direction=="hyper" & primary$genes$gst_class=="both")[1]
linked <- primary$links$peak_row[primary$links$query==first_both]
print(primary$genes[first_both,])
print(peaks[linked[up[linked] | down[linked]],c(key,"Fold","FDR","SYMBOL")])

# 3. Keep every tested gene as well as a subset touching any GST test.
# The two directions are not mutually exclusive. Save all four outcomes
# before defining the denominator for each odds ratio in 65gg02.
comparisons <- list(
   legacy_q_dedup_inclusive=link_peaks(by_gene,by_gene$start,by_gene$end),
   legacy_q_dedup_half_open=link_peaks(by_gene,by_gene$start+1L,by_gene$end),
   interval_records_half_open=link_peaks(intervals,intervals$start+1L,intervals$end),
   interval_records_autosomal_half_open=link_peaks(auto,auto$start+1L,auto$end),
   interval_records_autosomal_gtf=primary)
counts <- function(d,population) {
  do.call(rbind,lapply(unique(d$direction),function(direction) {
    x <- d[d$direction==direction,]
    data.frame(population,methylation=direction,N=nrow(x),up_only=sum(x$gst_class=="up_only"),
       down_only=sum(x$gst_class=="down_only"),both=sum(x$gst_class=="both"),
       neither=sum(x$gst_class=="neither"),num_GST_peak_supported=sum(x$tested_count>0),
       median_tested_count=median(x$tested_count),median_gene_length=median(x$end-x$start),
       median_intersected_width=median(x$last_base_1-x$first_base_1+1L))
  }))
}
summary <- do.call(rbind,lapply(names(comparisons),function(name) {
  d <- comparisons[[name]]$genes
  write_precise(d,file.path(gene_out,paste0(name,".tsv.gz")))
  rbind(counts(d,name),counts(d[d$tested_count>0,],paste0(name,"_GST_tested")))
}))
stopifnot(all(with(summary,N==up_only+down_only+both+neither)))
print(subset(summary,!grepl("_GST_tested$",population)))
write_precise(summary,file.path(gene_out,"overlap_categories.tsv"))
saveRDS(lapply(comparisons,"[[","links"),file.path(gene_out,"overlap_links.rds"))
saveRDS(lapply(comparisons,"[[","genes"),file.path(gene_out,"overlap_inputs.rds"))
cat("Saved five interval definitions and both GST eligibility rules in",gene_out,"\n")
