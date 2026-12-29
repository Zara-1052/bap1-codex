# Rscript verification/contacts/check_90k.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
v <- file.path(study,"verify")
out <- "90_genotype/tables"
read <- function(f) fread(file.path(out,f))
other <- function(f) fread(file.path(v,"results",f))
# Exact for base counts, exon keys, events and printed labels. Allow 1e-13
# on the independently normalized 12b depths for decimal transfer.
checks <- list()
for (f in c("bap1_deletion_per_library.tsv","bap1_exon_coverage.tsv","bap1_splice_junctions.tsv")) {
    expected <- fread(file.path(study,"results/rna_bam_adult",f),na.strings=c("","NA"))
    current <- fread(file.path("12_splicing/tables",f),na.strings=c("","NA"))
    checks[[f]] <- check_columns(current,expected,paste("12b to original audit",f),
                       tolerance=1e-13,exact=setdiff(names(current),grep("depth",names(current),value=TRUE)))
}
counts <- read("star_aligned_bases.tsv")
baseline <- fread("12_splicing/tables/bap1_exon_coverage.tsv")
checks$individual <- check_columns(counts,baseline[,.(library=sample,exon,bases=aligned_bases)],
                  "bedcov vs CIGAR reader",keys=c("library","exon"))
depth <- read("star_depth.tsv")
checks$coverage <- check_columns(depth,other("rna_bam_depth.tsv"),"verifier's numeric exon sets",keys="library")
release <- fread(file.path(v,"results/rna_bam_retention.txt"),sep="\t",header=FALSE)
release <- release[,.(library=V1,ratio=as.numeric(sub(".* ","",V2)),retention=as.numeric(sub(".* ","",V3)))]
checks$ratios <- check_columns(depth[,.(library,ratio=round(ratio,4),retention=round(retention,3))],
                              release,"pooled base ratios",keys="library")
events <- read("star_junctions.tsv")
checks$events <- check_columns(events,other("star_sj_bap1.tsv"),"direct SJ read",keys="library")
pairs <- fread(file.path(v,"results/star_input_reads.tsv"),header=FALSE,col.names=c("library","input_pairs"))
checks$inputs <- check_columns(events,pairs,"STAR denominators",keys="library")
prob <- fread(text=paste(grep("^RNAseq",readLines(file.path(v,"logs/junction_test.log")),value=TRUE),collapse="\n"),
              sep="\t",header=FALSE)
prob <- prob[,.(library=V1,p_zero_if_het=as.numeric(sub(".*=","",V4)),p_zero_if_mut=as.numeric(sub(".*=","",V5)))]
checks$prob <- check_columns(events[ctrl==TRUE,.(library,p_zero_if_het=round(p_zero_if_het,3),
                                     p_zero_if_mut=signif(p_zero_if_mut,3))],prob,"STAR tail",keys="library")
write_comparisons(checks,"90k.tsv")
