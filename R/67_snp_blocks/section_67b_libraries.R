# 67_snp_blocks/section_67b_libraries.R
# Which preparations can reveal strain background from the read bases themselves?
# Unit    One full-depth or subsampled BAM with assay, label and available public metadata.
# Inputs  10a adult RNA, 20a public and laboratory keys, 28 spike alignment receipts and the 63a BAM list.
# Outputs 67_snp_blocks/tables/{libraries,sex_idxstats,subsample_support,atac_coverage}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67b_libraries.R

source("shared/precision.R")
source("63_chromatin_identity/bap1_fragments.R")
out <- "67_snp_blocks/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
subsamples <- Sys.getenv("BAP1_SPIKE_BAMS",file.path(work,"scratch/opus/spike/bam"))
rna_root <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"rnaseq/mouse/aligned")
rna <- subset(read.delim("10_rna/tables/public_rnaseq_biology.tsv"),stage=="adult")
public <- read.delim("20_fragments/tables/public_metadata.tsv")
aligned <- read.delim("20_fragments/tables/local_bams.tsv")
cohort <- subset(read.delim("63_chromatin_identity/tables/libraries.tsv"),source=="bam")
spike <- subset(read.delim("28_spike/tables/input/alignment_receipts.tsv"),role=="mouse_sub")
survey <- read.delim("28_spike/tables/mouse/mouse_depths.tsv")
data.table::setDTthreads(1L)
record <- function(id,assay,label,bam,full=TRUE) {
  data.frame(lib=id,assay=assay,genotype=label,depth=if (full) "full" else "subsampled",
             sorted=full,reference=if (full) "lab_masked_mm10" else "full_mm10",bam=bam)
}

# 1. The 4 M-pair spike inputs were subsampled again before alignment
# to full mouse sequence. The original BAMs contain approximately a
# million pairs each. These can supply bases where fragment tables cannot.
files <- sort(Sys.glob(file.path(subsamples,"*.mouse_sub.bam")),method="radix")
id <- sub("[.]mouse_sub[.]bam$","",basename(files))
proof <- spike[match(id,spike$library),]
support <- survey[match(id,survey$library),]
stopifnot(identical(id,proof$library),identical(id,support$library),
          identical(basename(files),proof$file),all(file.size(files)==proof$bytes))
support$md5 <- unname(tools::md5sum(files))
if (any(support$md5!=proof$md5)) stop("Subsample changed ",id[which(support$md5!=proof$md5)[1]])
small <- record(id,sub("Late.*","",id),ifelse(grepl("Ctrl",id),"ctrl","mut"),files,FALSE)
print(head(support[c("library","trimmed_pairs","mouse_sub_pairs","md5")]))
write_precise(support,file.path(out,"subsample_support.tsv"))

# 2. The full-depth set uses indexed laboratory alignments. Preserve
# the earlier RING1B pair for historical analysis. The developmental
# wild-type series is a separate reference, outside the mutant comparison.
a <- subset(cohort,mark=="ATAC")
atac <- record(sub("ATAC_","ATAC",a$library),"ATAC",a$label,a$path)
b <- subset(aligned,assay=="Ring1B")
ring <- record(b$sample,"RING1B",b$gt,b$bam)
rna <- rna[order(rna$public_name,method="radix"),]
nuclear <- record(rna$public_name,"RNA",rna$condition,file.path(rna_root,paste0(rna$public_name,
                                                           "_Aligned.sortedByCoord.out.bam")))
dev <- subset(cohort,mark=="H2AK119ub_WTdev" & stage=="late")
wild <- record(paste0("DevWT_H2AK119ub_late",dev$rep),"DevWT_H2AK119ub","wt_development",dev$path)
libraries <- rbind(small,atac,ring,nuclear,wild)
stopifnot(!anyDuplicated(libraries$lib),!anyDuplicated(public$public_name))
match_id <- match(libraries$lib,public$public_name)
fields <- c("run_accession","age","collection_date","birth_date","sex")
libraries[fields] <- public[match_id,fields]
libraries$bam_bytes <- file.size(libraries$bam)
if (anyNA(libraries$bam_bytes)) stop("Absent BAM ",libraries$bam[which(is.na(libraries$bam_bytes))[1]])
print(with(libraries,table(assay,genotype,depth)))
print(subset(libraries,is.na(run_accession),c(lib,assay)))
write_precise(libraries,file.path(out,"libraries.tsv"))

# 3. Use the index for mapped record counts, including both mates.
# The sex-chromosome denominators count only the canonical autosomes.
full <- subset(libraries,sorted)
depth <- do.call(rbind,lapply(seq_len(nrow(full)),function(i) {
  x <- Rsamtools::idxstatsBam(full$bam[i])
  auto <- sum(x$mapped[grepl("^chr[0-9]+$",x$seqnames)])
  cy <- x$mapped[x$seqnames=="chrY"]
  cx <- x$mapped[x$seqnames=="chrX"]
  data.frame(lib=full$lib[i],autosomal_reads=auto,chrX_reads=cx,chrY_reads=cy,
             Y_per_auto=cy/auto,X_per_auto=cx/auto)
}))
write_precise(depth,file.path(out,"sex_idxstats.tsv"))

# 4. This separate ATAC test uses the review's wider deletion segment,
# both mates, and 1-based samtools endpoints. It differs from 63c.
count_query <- function(path,start,end) {
  reads <- scan_interval(path,"chr14",start-1L,end,c("flag","mapq"))
  sum(reads$mapq>=30L & bitwAnd(reads$flag,2L)!=0L)
}
coverage <- do.call(rbind,lapply(seq_len(nrow(atac)),function(i) {
  path <- atac$bam[i]
  segment <- count_query(path,31253700L,31257150L)
  flank <- count_query(path,31249000L,31253450L)+count_query(path,31257400L,31261000L)
  data.frame(lib=atac$lib[i],deleted_segment_reads=segment,flank_reads=flank,ratio=segment/flank)
}))
print(coverage)
write_precise(coverage,file.path(out,"atac_coverage.tsv"))
cat("Saved",nrow(libraries),"libraries and",nrow(depth),"index summaries to",out,"\n")
