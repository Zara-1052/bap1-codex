# 65_gst_genes/section_65gg16_atac_eligibility.R
# Which baseline predictors require an assigned control ATAC peak?
# Unit    One control ATAC interval, then one eligible gene per annotation version.
# Inputs  64a ATAC paths, three batch-1 control narrowPeak BEDs and 66t0 Entrez symbol releases.
# Outputs 65_gst_genes/tables/atac_baseline_{consensus.tsv.gz,links.tsv.gz,counts.tsv.gz,versions.tsv}.
# From research/R on EC2 in mariner_env with astra-R run
# Rscript 65_gst_genes/section_65gg16_atac_eligibility.R

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(org.Mm.eg.db)
  library(GenomicRanges)
  library(data.table)
})
source("65_gst_genes/gene_inputs.R")
source("64_atac/peak_intervals.R")
files <- read.delim("64_atac/tables/input_paths.tsv")
controls <- subset(files,at_copy & grepl("^ATACctrl[123]$",library))
raw <- file.path(assay_root,"peaks/atac_seq/raw",basename(controls$raw_copy))
stopifnot(length(raw)==3L,all(startsWith(basename(raw),"250310")))
standard <- paste0("chr",c(1:19,"X","Y"))
# Unlike the ten-source union in 64e2, the control predictor starts
# from only three March controls. Keep each base supported by two or
# more distinct libraries, merging adjacent pieces in BED coordinates.
inputs <- lapply(raw,function(path) subset(read_bed(path),chr %in% standard))
names(inputs) <- controls$library
print(vapply(inputs,nrow,integer(1)))
peaks <- as.data.table(shared_bases(inputs,minimum=2L))
support <- vapply(inputs,function(d)
       overlapsAny(bed_ranges(peaks),bed_ranges(d)),logical(nrow(peaks)))
stopifnot(all(rowSums(support)>=2L))
write_precise(data.frame(peaks,support),file.path(gene_out,"atac_baseline_consensus.tsv.gz"))
symbols <- read_gst("Entrez_symbols.tsv.gz",file.path(assay_tables,"legacy86"))
stopifnot(!anyDuplicated(symbols$gene_id))
print(head(peaks))
print(vapply(c("ChIPseeker","TxDb.Mmusculus.UCSC.mm10.knownGene","org.Mm.eg.db"),
             function(x) as.character(packageVersion(x)),""))

# 1. The original loader passed the BED start directly to GRanges.
# Retain that calculation. A separate branch restores the standard
# half-open BED convention by adding one to the closed start.
annotate_control <- function(first,label) {
  d <- GRanges(peaks$chr,IRanges(first,peaks$end))
  mcols(d)$input <- seq_len(nrow(peaks))
  link <- annotatePeak(d,TxDb=TxDb.Mmusculus.UCSC.mm10.knownGene,
       annoDb="org.Mm.eg.db",level="gene",verbose=FALSE)
  rows <- as.data.frame(link)
  stopifnot(!anyDuplicated(rows$input),all(rows$start==first[rows$input]),
            all(rows$end==peaks$end[rows$input]))
  i <- match(seq_len(nrow(peaks)),rows$input)
  j <- match(as.character(rows$geneId[i]),symbols$gene_id)
  data.table(geometry=label,input_row=seq_len(nrow(peaks)),chr=peaks$chr,start=peaks$start,end=peaks$end,
         first_base_1=first,annotated=!is.na(i),geneId=as.character(rows$geneId[i]),
         distanceToTSS=rows$distanceToTSS[i],v320=rows$SYMBOL[i],v321=symbols$v321[j],v322=symbols$v322[j])
}
earlier <- annotate_control(peaks$start,"as_written")
bed <- annotate_control(peaks$start+1L,"half_open")
print(table(earlier$annotated,bed$annotated))
print(head(earlier[!is.na(geneId) & v320!=v321]))
links <- rbind(earlier,bed)
write_precise(links,file.path(gene_out,"atac_baseline_links.tsv.gz"))

# 2. A gene can be assigned many peaks. The audit's predictor counts
# all assignments, not peaks falling inside the gene body. The inner
# join in 65gg17 excludes genes without an assigned control peak.
long <- melt(links,id.vars=c("geometry","input_row"),measure.vars=c("v320","v321","v322"),
             variable.name="release",value.name="gene")
counts <- long[!is.na(gene) & nzchar(gene),.(atac_count=.N),by=.(geometry,release,gene)]
summary <- counts[,.(genes=.N,assigned=sum(atac_count),max_count=max(atac_count)),
                     by=.(geometry,release)]
print(summary)
write_precise(counts,file.path(gene_out,"atac_baseline_counts.tsv.gz"))
write_precise(summary,file.path(gene_out,"atac_baseline_versions.tsv"))
cat("Saved assignments of",nrow(peaks),"control peaks and six gene lists in",gene_out,"\n")
