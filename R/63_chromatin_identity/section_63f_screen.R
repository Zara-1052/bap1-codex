# 63_chromatin_identity/section_63f_screen.R
# Which 260812 libraries can we still inspect at Bap1, chrY and Cre?
# Unit    One candidate read pair from two lanes of one library.
# Inputs  63a paths, lab hard-masked mm10 FASTA, X03453.1, surviving local SAMs.
# Outputs 63_chromatin_identity/tables/screen.tsv, screen_reference.fa, historical_patterns.tsv.gz.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63f_screen.R

source("shared/precision.R")
out <- "63_chromatin_identity/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- Sys.getenv("BAP1_LAB_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
cre_fasta <- file.path(work,"retained/noncg/src/X03453.1.fa")
surviving <- file.path(work,"retained/opus/fastq_260812_bap1_locus")
alignments <- "63_chromatin_identity/alignments"
libraries <- read.delim(file.path(out,"libraries.tsv"))
dir.create(alignments,recursive=TRUE,showWarnings=FALSE)
index <- file.path(tempdir(),"mini")
data.table::setDTthreads(1L)

# 1. The lab reference is hard-masked. Keep Ns exactly where the
# aligner encounters them. The archived P1 sequence has the same
# 1,553 bases in the spike and non-CG releases.
fetch <- function(chrom,left,right) {
  range <- GenomicRanges::GRanges(chrom,IRanges::IRanges(left+1L,right))
  sequence <- as.character(Rsamtools::scanFa(fasta,range))
  stopifnot(nchar(sequence)==right-left)
  unname(sequence)
}
cre <- unname(as.character(Biostrings::readDNAStringSet(cre_fasta)))
reference <- c(bap1_31233400=fetch("chr14",31233400L,31277400L),
               chrY_700000=fetch("chrY",700000L,1400000L),cre=cre)
print(nchar(reference))
stopifnot(length(cre)==1L,nchar(cre)==1553L)
writeLines(as.vector(rbind(paste0(">",names(reference)),reference)),file.path(out,"screen_reference.fa"))

# 2. The initial 32-mer search ran too slowly. Preserve the exact
# dictionary for that attempt separately from the local alignment.
sample_words <- function(sequence,step,region) {
  starts <- seq.int(1L,nchar(sequence)-31L,by=step)
  words <- substring(sequence,starts,starts+31L)
  data.frame(region=region,word=words[!grepl("N",words,fixed=TRUE)])
}
all_words <- rbind(sample_words(fetch("chr14",31243400L,31267400L),8L,"bap1"),
                   sample_words(reference["chrY_700000"],32L,"chrY"),
                   sample_words(cre,4L,"cre"))
# The first appearance determined order. The last assignment won
# if the same word occurred in more than one region.
forward <- unique(all_words$word)
index_last <- nrow(all_words)+1L-match(forward,rev(all_words$word))
reverse <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(forward)))
patterns <- data.frame(region=rep(all_words$region[index_last],each=2),
                       word=as.vector(rbind(forward,reverse)))
print(table(all_words$region[index_last]))
cat(length(unique(patterns$word)),"distinct two-strand patterns\n")
write_precise(patterns,file.path(out,"historical_patterns.tsv.gz"))

# 3. Local alignment admits clipped reads and candidate pairs.
# The full genome in 63g determines the final mapping quality.
stopifnot(system2("bowtie2-build",c("-q","--threads",4L,file.path(out,"screen_reference.fa"),index))==0L)
jobs <- subset(libraries,source=="fastq")
jobs <- jobs[order(jobs$batch,jobs$rep),]
screen <- jobs[c("library","path")]
screen$raw_files <- 0L
screen$supplied_sam <- file.exists(file.path(surviving,jobs$library,"mini.sam"))
screen$source <- "absent"
for (i in seq_len(nrow(jobs))) {
  id <- jobs$library[i]
  first <- strsplit(jobs$path[i],";",fixed=TRUE)[[1]]
  second <- sub("_R1_001","_R2_001",first,fixed=TRUE)
  stopifnot(length(first)==2L,all(second!=first))
  screen$raw_files[i] <- sum(file.exists(c(first,second)))
  if (screen$raw_files[i]==4L) {
    # Keep lane 4 then lane 5 on both sides. Bowtie2 also accepts
    # comma-separated gzipped files, preserving the two input streams.
    target <- file.path(alignments,id)
    dir.create(target,showWarnings=FALSE)
    args <- c("-p",3L,"--local","--no-unal","-x",index,
              "-1",paste(first,collapse=","),"-2",paste(second,collapse=","),
              "-S",file.path(target,"mini.sam"))
    stopifnot(system2("bowtie2",args,stderr=file.path(target,"mini.bowtie2.log"))==0L)
    screen$source[i] <- "realigned"
  } else if (screen$supplied_sam[i]) screen$source[i] <- "retained SAM"
}
print(screen[c("library","raw_files","source")])
write_precise(screen,file.path(out,"screen.tsv"))
cat("Saved screening record for",nrow(screen),"libraries in",out,"\n")
