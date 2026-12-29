# 28_spike/section_28o_competitive_reference.R
# Which candidate genomes and vector sequences competed with mouse
# alignments? Which intervals were excluded from the calibration?
# Unit: a FASTA contig and a half-open exclusion interval.
# Inputs: local reference FASTAs and the matching RefSeq annotation.
# Outputs: tables/reference/ sizes, interval mask and reference receipts.
# The rebuilt FASTAs and Bowtie indexes stay in BAP1_SPIKE_REBUILD.
# Working directory: research/R
# Rscript 28_spike/section_28o_competitive_reference.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
raw <- file.path(work,"scratch/opus/spike/refs")
replay <- Sys.getenv("BAP1_SPIKE_REBUILD",file.path(Sys.getenv("TMPDIR",tempdir()),"spike_rebuilt"))
dest <- file.path(replay,"refs")
out <- "28_spike/tables/reference"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
gff_name <- "GCF_000005845.2_ASM584v2_genomic.gff.gz"
mariner <- file.path(work,"environments/mariner_env/bin")
threads <- Sys.getenv("BAP1_SPIKE_THREADS","4")
accessions <- c(ecoli_MG1655="NC_000913.3",lambda="NC_001416.1",pUC19="L09137.2",
    P1_cre="X03453.1",phiX174="NC_001422.1",pBR322="J01749.1",Tn5_neo="V00618.1",SV40="J02400.1")

# 28o.1  Distinguish the bacterial chromosome from vector-like alignments ----
# Use each supplied sequence once and give contigs unique labels.
# Retain the eight assembled fly chromosomes in the order of the FASTA.
one_record <- function(file) {
  d <- Biostrings::readDNAStringSet(file)
  stopifnot(length(d)==1L)
  d[[1L]]
}
single <- Biostrings::DNAStringSet(lapply(file.path(raw,paste0(accessions,".fa")),one_record))
names(single) <- names(accessions)
yeast <- Biostrings::readDNAStringSet(file.path(raw,"sacCer3.fa.gz"))
names(yeast) <- paste0("yeast_",sub(" .*","",names(yeast)))
fly <- Biostrings::readDNAStringSet(file.path(raw,"dm6.fa.gz"))
names(fly) <- sub(" .*","",names(fly))
assembled <- c("chr2L","chr2R","chr3L","chr3R","chr4","chrX","chrY","chrM")
fly <- fly[names(fly) %in% assembled]
stopifnot(setequal(names(fly),assembled))
names(fly) <- paste0("fly_",names(fly))
combined <- c(single,yeast,fly)
nonmouse <- data.table(contig=names(combined),size_bp=Biostrings::width(combined))
stopifnot(!anyDuplicated(nonmouse$contig),all(nonmouse$size_bp>0L))
print(nonmouse[1:8])
write_precise(nonmouse,file.path(out,"nonmouse_contigs.tsv"))

# The second pass examined local alignments of individual mates.
# Keep its original vector order and an 8.5 kb chromosome segment.
vectors <- single[c("pUC19","pBR322","P1_cre","Tn5_neo","SV40","lambda","phiX174")]
lac <- Biostrings::subseq(single["ecoli_MG1655"],start=360000L+1L,end=368500L)
names(lac) <- "ecoli_lac_360000_368500"
vectors <- c(vectors,lac)
Biostrings::writeXStringSet(combined,file.path(dest,"nonmouse.fa"),width=80L)
Biostrings::writeXStringSet(vectors,file.path(dest,"vectors.fa"),width=80L)

# 28o.2  Recreate the reported guard intervals from the GFF ----
# Convert 1-based closed coordinates to BED before expanding. Merge
# overlapping or directly adjacent intervals to avoid double-subtraction.
records <- readLines(file.path(raw,gff_name))
features <- fread(text=paste(records[!startsWith(records,"#")],collapse="\n"),
   sep="\t",header=FALSE,select=c(1,3,4,5,9),col.names=c("ref","type","start","end","attributes"))
features[,kind:=fcase(type=="rRNA","rrn",type=="mobile_genetic_element","mobile",
  type=="gene" & grepl("(^|;)gene=lac[AYZI](;|$)",attributes),"lac",default=NA_character_)]
guards <- features[!is.na(kind)]
stopifnot(all(guards$ref=="NC_000913.3"))
guards[,flank:=c(rrn=500L,mobile=200L,lac=1000L)[kind]]
guards[,c("lo","hi"):=list(start-1L-flank,end+flank)]
setorder(guards,lo,hi)
guards[,component:=cumsum(lo>shift(cummax(hi),fill=-1L))]
mask <- guards[,.(chrom="ecoli_MG1655",start=min(lo),end=max(hi),
                      kind=paste(unique(kind),collapse=",")),by=component][,!"component"]
stopifnot(all(mask$start>=0),all(mask$end<=nonmouse[contig=="ecoli_MG1655",size_bp]))
print(guards[, .N,by=kind])
print(mask[,.(intervals=.N,bases=sum(end-start)),by=kind])
write_precise(guards,file.path(out,"features.tsv"))
write_precise(mask,file.path(out,"ecoli_mask.tsv"))

# 28o.3  Rebuild both indexes and record the actual input files ----
input <- file.path(raw,c(paste0(accessions,".fa"),"dm6.fa.gz","sacCer3.fa.gz",gff_name,"lab_Truseq3.PE.fa"))
for (target in c("vectors","nonmouse")) {
  file <- file.path(dest,paste0(target,".fa"))
  rc <- system2(file.path(mariner,"samtools"),c("faidx",shQuote(file)))
  if (rc!=0L) stop("Indexing failed for ",file)
  rc <- system2(file.path(mariner,"bowtie2-build"),
      c("--threads",threads,shQuote(file),shQuote(file.path(dest,target))))
  if (rc!=0L) stop("Bowtie2 index failed for ",file)
}
receipt <- function(files,label) data.table(role=label,file=basename(files),bytes=file.size(files),
                                             md5=unname(tools::md5sum(files)))
generated <- list.files(dest,pattern="\\.(fa|fai|bt2)$",full.names=TRUE)
manifest <- rbind(receipt(input,"source"),receipt(generated,"rebuilt"))
write_precise(manifest,file.path(out,"references.tsv"))
cat("Saved reference definitions and receipts in",out,"\n")
