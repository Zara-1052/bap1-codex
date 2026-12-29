# 29_merged_genes/section_29mg01_counted_units.R
# Did each interval behind supplementary Figure S5 represent one protein-coding gene?
# Unit    A raw RefSeq transcript and a strand-independent union of overlapping spans.
# Inputs  The 29c01 source list, original curated RefSeq BED, v2 DiffBind
#         report and laboratory manuscript text.
# Outputs 29_merged_genes/tables/ individual transcript assignments, full
#         unions, reported and omitted intervals, checked.tsv and label_impact.tsv.
# From research/R in mariner_env run
# Rscript 29_merged_genes/section_29mg01_counted_units.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_merged_genes/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sources <- fread("29_coding/tables/h3k27me1_sources.tsv")
labels <- c("dpa_v2","curated","unpublished")
files <- sources[match(labels,label)]
stopifnot(identical(files$label,labels),all(fingerprint(files$path)==files$sha))
paths <- setNames(files$path,files$label)
paper <- readLines(paths["unpublished"])
stopifnot(any(grepl("20519 protein coding genes",paper,fixed=TRUE)))
alpha <- .05

# 29mg01.1  Infer coding status from the BED coding boundaries ----
# The two coding coordinates are independent of the transcript name.
# An empty interval should coincide exactly with an NR_ accession.
transcripts <- fread(paths["curated"],header=FALSE,select=1:8,
     col.names=c("chrom","start","end","name","score","strand","cds_start","cds_end"))
transcripts[,coding:=cds_start<cds_end]
stopifnot(all(transcripts$cds_start<=transcripts$cds_end),all(transcripts$start<transcripts$end),
          all(transcripts$strand %in% c("+","-")))
unexpected <- transcripts[coding==startsWith(name,"NR_")]
if (nrow(unexpected)) {
  print(head(unexpected))
  stop("Coding interval and transcript prefix disagree")
}
print(transcripts[,.N,by=.(prefix=sub("_.*","",name),coding)])

# 29mg01.2  Use actual overlaps, preserving abutting transcript boundaries ----
# BED [start,end) becomes [start+1,end] for GRanges. A gap of zero
# keeps abutting transcripts separate. A chain of overlapping spans
# can join many transcripts, including members on opposite strands.
ranges <- as_bed_ranges(transcripts)
unions <- GenomicRanges::reduce(ranges,ignore.strand=TRUE,min.gapwidth=0L,with.revmap=TRUE)
mapping <- S4Vectors::mcols(unions)$revmap
row <- unlist(mapping,use.names=FALSE)
group <- rep(seq_along(mapping),S4Vectors::elementNROWS(mapping))
stopifnot(identical(sort(row),seq_len(nrow(transcripts))))
index <- group[match(seq_len(nrow(transcripts)),row)]
transcripts[,cluster_start:=BiocGenerics::start(unions)[index]-1L]
transcripts[,cluster_end:=BiocGenerics::end(unions)[index]]
stopifnot(all(transcripts$cluster_start<=transcripts$start & transcripts$cluster_end>=transcripts$end))
merged <- transcripts[,.(coding=sum(coding),n=.N,strands=uniqueN(strand)),
             by=.(chrom,start=cluster_start,end=cluster_end)]
setorderv(merged,coordinates)
stopifnot(nrow(merged)==length(unions),!anyDuplicated(merged,by=coordinates))
write_precise(transcripts,file.path(out,"transcript_assignments.tsv.gz"))
write_precise(merged,file.path(out,"unions.tsv.gz"))

# 29mg01.3  Verify every reported interval without shifting a BED endpoint ----
# These historical left coordinates were used verbatim in the v2
# analysis. Check the sign against the mutant and control group levels.
report <- fread(paths["dpa_v2"],sep="\t",na.strings="NA")
setnames(report,"seqnames","chrom")
stopifnot(!anyDuplicated(report,by=coordinates))
unmatched <- report[!merged,on=coordinates]
omitted <- merged[!report,on=coordinates]
if (nrow(unmatched)) {
  print(head(unmatched))
  stop("Missing union for a v2 result")
}
observed <- merged[report,on=coordinates]
stopifnot(identical(observed$chrom,report$chrom),all(observed$start==report$start & observed$end==report$end))
wrong_sign <- observed[FDR<alpha & sign(Conc_mut-Conc_ctrl)!=sign(Fold)]
if (nrow(wrong_sign)) {print(head(wrong_sign)); stop("Inconsistent direction")}
write_precise(observed,file.path(out,"reported.tsv.gz"))
write_precise(omitted,file.path(out,"absent_from_report.tsv.gz"))

# 29mg01.4  Quantify the label error separately from a change of population ----
# The non-mitochondrial panel includes sex chromosomes. A corrected
# label preserves the original estimates. Requiring any coding member
# would create a different subset and still would not identify one gene.
panel <- observed[chrom!="chrM"]
panel[,state:=fifelse(FDR>=alpha,"other",fifelse(Fold>0,"gain","loss"))]
sets <- list(non_mito=panel,no_CDS=panel[coding==0L],two_strands=panel[strands==2L],multiple=panel[n>1L])
summarize <- function(x) x[,.(n=.N,other=sum(state=="other"),gain=sum(state=="gain"),loss=sum(state=="loss"))]
checked <- rbindlist(lapply(sets,summarize),idcol="group")
print(checked)
example <- panel[coding==0L & state=="gain"][1L]
print(example)
print(transcripts[chrom==example$chrom & cluster_start==example$start & cluster_end==example$end])
comparison <- rbindlist(list(released=summarize(panel),coding_member=summarize(panel[coding>0L])),
                        idcol="population")
comparison[,label:=c("Merged RefSeq intervals","Merged RefSeq intervals with a coding member")]
print(comparison)
write_precise(panel,file.path(out,"non_mito.tsv.gz"))
write_precise(checked,file.path(out,"checked.tsv"))
write_precise(comparison,file.path(out,"label_impact.tsv"))
cat(nrow(report)-nrow(panel),"mitochondrial results omitted. Saved review tables in",out,"\n")
