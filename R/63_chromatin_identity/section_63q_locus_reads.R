# 63_chromatin_identity/section_63q_locus_reads.R
# Which Bap1-locus reads have sequence evidence for a floxed or recombined allele?
# Unit    One primary read with either loxP arm, including a placed unmapped mate.
# Inputs  63a indexed BAMs, first-generation H2A.Z family copies and hard-masked mm10.
# Outputs 63_chromatin_identity/tables/{loxp_probe,loxp_reads,loxp_sequences}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63q_locus_reads.R

source("shared/precision.R")
out <- "63_chromatin_identity/tables"
root <- file.path(Sys.getenv("LAB_ROOT","/data/rs_256"),"workdir/aligned.aug10")
fasta <- Sys.getenv("BAP1_LAB_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
libraries <- read.delim(file.path(out,"libraries.tsv"))
bams <- subset(libraries,source=="bam",select=c("library","path"))
extra <- sort(unlist(lapply(c("early","late"),function(stage)
  Sys.glob(file.path(root,paste0("H2AZ_*_",stage,"_sorted/sorted_H2AZ*_",stage,"_aligned_reads.bam"))))),
  method="radix")
id <- sub("_aligned_reads.bam$","",sub("^sorted_","",basename(extra)))
bams <- rbind(bams,data.frame(library=paste0("gen1:",id),path=extra))
arms <- c("ATAACTTCGTATA","TATACGAAGTTAT")
left_edge <- 31248000L
right_edge <- 31262000L
data.table::setDTthreads(1L)

# 1. Use SAM fields directly so that the mapped partner's position
# remains observable on unmapped reads. A strict mapped-only query
# would remove the evidence we are looking for.
read_window <- function(path) {
  text <- system2("samtools",c("view",path,"chr14:31250001-31260000"),stdout=TRUE)
  if (!is.null(attr(text,"status"))) stop("Could not read ",path)
  records <- t(vapply(strsplit(text,"\t",fixed=TRUE),function(r) r[c(1,2,4,10)],character(4)))
  flags <- as.integer(records[,2])
  observed <- data.frame(read=records[,1],unmapped=bitwAnd(flags,4L)>0L,
                         placed_at=as.integer(records[,3])-1L,seq=records[,4])
  observed[bitwAnd(flags,2304L)==0L,,drop=FALSE]
}
probes <- candidates <- list()
for (i in seq_len(nrow(bams))) {
  row <- bams[i,]
  reads <- read_window(row$path)
  positive <- grepl(arms[1],reads$seq,fixed=TRUE) | grepl(arms[2],reads$seq,fixed=TRUE)
  probes[[i]] <- data.frame(row,reads=nrow(reads),unmapped_placed=sum(reads$unmapped),
      loxp_arm_reads=sum(positive),loxp_arm_unmapped=sum(positive & reads$unmapped))
  if (any(positive)) candidates[[row$library]] <- data.frame(library=row$library,reads[positive,])
}
counts <- do.call(rbind,probes)
observations <- do.call(rbind,candidates)
distinct <- observations[!duplicated(observations[c("library","read","seq")]),]
print(subset(counts,loxp_arm_reads>0,select=-path))
write_precise(counts,file.path(out,"loxp_probe.tsv"))
cat(nrow(observations),"positive records,",nrow(distinct),"after collapsing exact repeats by name\n")

# 2. Search each flank for the first 16-mer with a single occurrence
# on a strand of the 14 kb neighborhood. A forward match wins a tie.
range <- GenomicRanges::GRanges("chr14",IRanges::IRanges(left_edge+1L,right_edge))
reference <- Rsamtools::scanFa(fasta,range)[[1]]
reverse <- Biostrings::reverseComplement(reference)
locate <- function(sequence) {
  if (nchar(sequence)<16L) return(NA_integer_)
  for (i in seq_len(nchar(sequence)-15L)) {
    word <- substr(sequence,i,i+15L)
    forward_hits <- Biostrings::matchPattern(word,reference)
    if (length(forward_hits)==1L) return(left_edge+IRanges::start(forward_hits)-1L)
    reverse_hits <- Biostrings::matchPattern(word,reverse)
    if (length(reverse_hits)==1L) return(right_edge-IRanges::start(reverse_hits)+1L-16L)
  }
  NA_integer_
}
location <- function(pos) {
  if (is.na(pos)) return(NA_character_)
  if (pos>=31253575L-300L && pos<=31254033L+300L) return("i5")
  if (pos>=31256791L-300L && pos<=31257289L+300L) return("i12")
  "elsewhere"
}
classify <- function(sequence) {
  sites <- unlist(lapply(arms,function(arm) as.integer(gregexpr(arm,sequence,fixed=TRUE)[[1]])))
  first <- min(sites[sites>0L])
  after <- max(sites)+13L
  left <- substr(sequence,max(1L,first-60L),first-1L)
  right <- substr(sequence,after,after+59L)
  lp <- locate(left)
  rp <- locate(right)
  genes <- na.omit(c(location(lp),location(rp)))
  type <- "other"
  if (length(genes)==1L) type <- paste0("one_side_",genes[1])
  if (length(genes)==2L) {
    if (all(genes=="i5")) type <- "fl_intron5"
    if (all(genes=="i12")) type <- "fl_intron12"
    if (setequal(genes,c("i5","i12"))) type <- "delta"
  }
  data.frame(config=type,left_len=first-1L,right_len=nchar(sequence)-after+1L,left_pos=lp,right_pos=rp)
}
classification <- do.call(rbind,lapply(distinct$seq,classify))
classified <- cbind(distinct,classification)
write_precise(classified,file.path(out,"loxp_reads.tsv"))
print(with(classified,table(library,config)))

# 3. The published narrative used sequence signatures from inspection,
# beyond what either mapped flank alone established. These short motifs
# come from the recorded read alignments. Score only exact adjacency
# in either orientation and keep partial motifs separate.
# The incomplete intron-5 signature is limited to the observed 12 bp
# on that side of the short ATAC_mut1 read.
lox <- "ATAACTTCGTATAGCATACATTATACGAAGTTAT"
link <- "TCTAGAAAGTATAGGAACTTCGTCGAG"
junction <- "GGTCTGAGCTCGCCATCAG"
other5 <- "GTCGAGATATCT"
other12 <- "GGCGCAACGCAATTAATG"
sequences <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(distinct$seq)))
motif_hit <- function(motif) grepl(motif,distinct$seq,fixed=TRUE) | grepl(motif,sequences,fixed=TRUE)
manual <- data.frame(classified[c("library","read","config","placed_at")],
  intact5=motif_hit(paste0(link,lox,other5)),
  intact12=motif_hit(paste0(other12,lox,junction)),
  recombined=motif_hit(paste0(link,lox,junction)))
print(subset(manual,intact5 | intact12 | recombined))
write_precise(manual,file.path(out,"loxp_sequences.tsv"))
cat("Saved both definitions and",nrow(counts),"BAM checks in",out,"\n")
