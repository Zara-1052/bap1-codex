# 90_genotype/section_90h_rna_probes.R
# Which RNA sequences can distinguish Bap1 recombination from Cre expression?
# Unit  distinct exon or splice-junction 25-mer, or a Cre 25- or 22-mer
# Inputs  vM10 GTF, mm10 genome, retained X03453.1 reference
# Outputs  90_genotype/tables/probes/ with all probe maps and exclusions
# Working directory  research/R. Rscript 90_genotype/section_90h_rna_probes.R

source("90_genotype/rna_words.R")
source("90_genotype/control_loci.R")
gtf <- "/data2/rs_256/rnaseq/mouse/gencode.vM10.annotation.gtf"
fasta <- "/data2/codex/work/reference_data/mm10.fa"
cre_reference <- "/data2/codex/work/retained/noncg/src/X03453.1.fa"
tx <- "ENSMUST00000022458.10"
out <- "90_genotype/tables/probes"
k <- 25L
min_side <- 8L
junctions <- data.table(left=c(4L,5L,12L,13L,5L),right=c(5L,6L,13L,14L,13L))
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 90h.1  Follow a single plus-strand transcript ----------------------------
# GTF endpoints are one-based inclusive. Subtract one only from the start.
command <- paste("grep -F",shQuote(paste0('transcript_id "',tx,'"')),shQuote(gtf))
annotation <- fread(cmd=command,sep="\t",quote="",header=FALSE)
exons <- annotation[V3=="exon",.(exon=as.integer(sub(".*exon_number ([0-9]+);.*","\\1",V9)),
                               chrom=V1,start0=V4-1L,end=V5,strand=V7)]
setorder(exons,exon)
stopifnot(identical(exons$exon,1:17),all(exons$chrom=="chr14" & exons$strand=="+"))
exons[,length:=end-start0]
sequence <- as.character(reference_windows(fasta,exons$chrom,exons$start0,exons$length))
genome <- as.character(reference_windows(fasta,"chr14",exons$start0[1]-20000L,
                                   exons$end[17]-exons$start0[1]+40000L))
genome <- paste0(genome,"N",reverse_complement(genome))
print(exons[exon %in% c(5,6,12,13)])

# 90h.2  Assign each 25-mer to a unique feature ----------------------------
# The 5-to-13 junction bypasses the floxed exons. A word must cross
# that boundary with at least eight bases on either side.
exon_words <- rbindlist(lapply(exons$exon,function(i)
    data.table(kmer=both_strands(words(sequence[i],k)),feature=paste0("exon_",i))))
junction_words <- function(a,b) {
    tail_length <- min(nchar(sequence[a]),k-min_side)
    left <- substring(sequence[a],nchar(sequence[a])-tail_length+1L)
    right <- substr(sequence[b],1L,k-min_side)
    starts <- seq_along(words(paste0(left,right),k))-1L
    eligible <- tail_length-starts>=min_side & k-tail_length+starts>=min_side
    probes <- words(paste0(left,right),k)[eligible]
    data.table(kmer=both_strands(probes),feature=paste0("junc_",a,"_",b))
}
skip_5_13 <- junction_words(5,13)
print(head(skip_5_13))
splice_words <- junctions[,junction_words(left,right),by=.(left,right)]
assigned <- unique(rbind(exon_words,splice_words[,.(kmer,feature)]))
assigned[,multi:=uniqueN(feature)>1L,by=kmer]
assigned[,in_genome:=FALSE]
assigned[startsWith(feature,"junc_"),in_genome:=vapply(kmer,grepl,TRUE,x=genome,fixed=TRUE)]
assigned[,kept:=!multi & !in_genome & !grepl("N",kmer,fixed=TRUE)]
dictionary <- assigned[kept==TRUE,.(kmer,feature)]
setorder(dictionary,kmer)
stopifnot(!anyDuplicated(dictionary$kmer))
exons[,kmers_per_orientation:=vapply(exon,function(i)
    sum(dictionary$feature==paste0("exon_",i))%/%2L,1L)]
print(assigned[, .N,by=.(multi,in_genome,kept)])
write_precise(exons,file.path(out,"bap1_exons_vM10.tsv"))
write_precise(dictionary,file.path(out,"bap1_kmer_map.tsv"))
write_precise(assigned[kept==FALSE],file.path(out,"bap1_excluded.tsv"))
writeLines(dictionary$kmer,file.path(out,"bap1_kmers.txt"))

# 90h.3  Separate the inherited loxP sequence from Cre expression ----------
# The original search used both orientations of the full P1 sequence
# except words overlapping loxP. The second search uses the ORF alone.
cre <- as.character(Biostrings::readDNAStringSet(cre_reference))
stopifnot(length(cre)==1L)
lox <- "ATAACTTCGTATAGCATACATTATACGAAGTTAT"
sites <- unlist(lapply(both_strands(lox),function(x) gregexpr(x,cre,fixed=TRUE)[[1]]))
sites <- sites[sites>0L]
probe <- data.table(kmer=words(cre,25L))
probe[,`:=`(start0=.I-1L,loxP=FALSE)]
for (h in sites) probe[start0<h-1L+nchar(lox) & start0+25L>h-1L,loxP:=TRUE]
long <- sort(both_strands(probe[!loxP & grepl("^[ACGT]+$",kmer),kmer]),method="radix")
start <- regexpr("ATGTCCAATTTACTGACCGTACACCAAAATTTGCC",cre,fixed=TRUE)[1]
stopifnot(start>0L)
frame <- seq(start,nchar(cre)-2L,by=3L)
codons <- substring(cre,frame,frame+2L)
end <- frame[which(codons %in% c("TAA","TAG","TGA"))[1]]+2L
orf <- substr(cre,start,end)
stopifnot(!is.na(end),!any(vapply(both_strands(lox),grepl,TRUE,x=orf,fixed=TRUE)))
short <- sort(both_strands(words(orf,22L)),method="radix")
cat("ORF",start,"through",end,"including stop. Probe counts",length(long),length(short),"\n")
write_precise(probe,file.path(out,"cre_source.tsv"))
writeLines(long,file.path(out,"cre_kmers.txt"))
writeLines(short,file.path(out,"cre_probes22.txt"))
writeLines(c(paste0(">cre_orf_X03453.1_",start,"_",end),orf),file.path(out,"cre_orf.fa"))
cat("Saved independent Bap1 and Cre probe sets to",out,"\n")
