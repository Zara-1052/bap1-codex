# 67_snp_blocks/section_67c_unmapped_reads.R
# Does the low Cre signal in ATAC_mut1 persist when placed unmapped reads are included?
# Unit    One read, counted once for each signature it carries, with no duplicate collapse.
# Inputs  67b ATAC BAMs and autosomal depth, retained P1 record and full UCSC mm10 sequence.
# Outputs 67_snp_blocks/tables/{flox_cre_atac,cre_recount,cre_hits,cre_normalization}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67c_unmapped_reads.R

source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "67_snp_blocks/tables"
atac <- subset(read.delim(file.path(out,"libraries.tsv")),assay=="ATAC")
depth <- read.delim(file.path(out,"sex_idxstats.tsv"))
fasta <- file.path(work,"reference_data/mm10_full/mm10.fa")
p1 <- file.path(work,"retained/noncg/src/X03453.1.fa")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. The two reviews used different exact matches. Both avoid the loxP
# site in the P1 record. Sample every 50th 25-mer starting at position
# 301 for the initial test, then every 24-mer starting at 101 for the
# independent test. Match the reverse complement in both cases.
both_orientations <- function(words) {
  reverse <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(words)))
  unique(c(words,reverse))
}
sequence <- as.character(Biostrings::readDNAStringSet(p1))[[1L]]
sparse_start <- seq(301L,1476L,by=50L)
sparse <- both_orientations(substring(sequence,sparse_start,sparse_start+24L))
all_starts <- 101L:(nchar(sequence)-23L)
dense <- both_orientations(substring(sequence,all_starts,all_starts+23L))
loxp <- both_orientations("ATAACTTCGTATAGCATACAT")
frt <- both_orientations("GAAGTTCCTATTCTCTAGAAA")
neighborhood <- GenomicRanges::GRanges("chr14",IRanges::IRanges(31230001L,31275000L))
bap1 <- as.character(Rsamtools::scanFa(fasta,neighborhood))[[1L]]
i <- seq_len(nchar(bap1)-19L)
genomic <- substring(bap1,i,i+19L)
genomic <- both_orientations(genomic[!grepl("N",genomic,fixed=TRUE)])
cat("Initial Cre words",length(sparse),"verification words",length(dense),
    "Bap1 neighborhood words",length(genomic),"\n")
# Use grep as an exact-string search over the union only. Each set,
# placement rule and the final count are evaluated in R below.
dictionary <- file.path(tempdir(),"candidate_words.txt")
writeLines(unique(c(sparse,dense,loxp,frt)),dictionary)
has_word <- function(read,dictionary) {
  width <- nchar(dictionary[1])
  if (nchar(read)<width) return(FALSE)
  starts <- seq_len(nchar(read)-width+1L)
  any(substring(read,starts,starts+width-1L) %in% dictionary)
}

# 2. Flag 4 retrieves every unmapped alignment. Its SAM reference name
# distinguishes an unplaced read (*) from one positioned by its mate.
# The mapped comparison covers only chr8:49,000,000–50,500,000, as in
# the verifier's command. It cannot rule out matches elsewhere.
candidates <- function(path,unmapped) {
  query <- if (unmapped) paste("-f 4",shQuote(path)) else
    paste("-F 4",shQuote(path),"chr8:49000000-50500000")
  cmd <- paste("set -o pipefail; samtools view",query,
    "| cut -f1,3,10 | { LC_ALL=C grep -F -f",shQuote(dictionary)," || test $? = 1; }")
  hits <- system2("bash",c("-c",shQuote(cmd)),stdout=TRUE)
  if (!is.null(attr(hits,"status"))) stop("Search failed for ",path)
  parts <- t(vapply(strsplit(hits,"\t",fixed=TRUE),function(line) {
    if (length(line)!=3L) stop("Unexpected SAM fields ",line[1])
    line
  },character(3)))
  d <- data.frame(name=parts[,1],chrom=parts[,2],sequence=parts[,3],stringsAsFactors=FALSE)
  d$unmapped <- rep(unmapped,nrow(d))
  d$unplaced <- d$chrom=="*"
  d$sparse <- vapply(d$sequence,has_word,TRUE,dictionary=sparse)
  d$dense <- vapply(d$sequence,has_word,TRUE,dictionary=dense)
  d$loxp <- vapply(d$sequence,has_word,TRUE,dictionary=loxp)
  d$frt <- vapply(d$sequence,has_word,TRUE,dictionary=frt)
  d$bap1 <- rep(FALSE,nrow(d))
  site <- d$loxp | d$frt
  d$bap1[site] <- vapply(d$sequence[site],has_word,TRUE,dictionary=genomic)
  d$read_id <- vapply(d$sequence,digest::digest,"",algo="sha256",serialize=FALSE,USE.NAMES=FALSE)
  d$sequence <- NULL
  d
}

# 3. Use the unmapped column of idxstats for the two read universes.
# Count support once per record even when a read has many matching words.
one_library <- function(row) {
  id <- row$lib
  fields <- system2("samtools",c("idxstats",row$bam),stdout=TRUE)
  index <- read.table(text=fields,col.names=c("chrom","length","mapped","unmapped"))
  all_unmapped <- sum(index$unmapped)
  unplaced <- index$unmapped[index$chrom=="*"]
  data <- depth[depth$lib==id,]
  negatives <- candidates(row$bam,FALSE)
  positive <- candidates(row$bam,TRUE)
  original <- subset(positive,unplaced)
  hits <- rbind(positive,negatives)
  hits$lib <- rep(id,nrow(hits))
  sparse_count <- sum(original$sparse)
  dense_count <- sum(positive$dense)
  cat(id,"unplaced",unplaced,"all unmapped",all_unmapped,"Cre",sparse_count,dense_count,"\n")
  first <- data.frame(lib=id,genotype=row$genotype,unmapped_reads=unplaced,cre_reads=sparse_count,
    cre_per_million_unmapped=sparse_count/unplaced*1e6,loxp_reads=sum(original$loxp),
    loxp_reads_with_bap1_flank=sum(original$loxp & original$bap1),frt_reads=sum(original$frt),
    frt_reads_with_bap1_flank=sum(original$frt & original$bap1),autosomal_reads=data$autosomal_reads,
    cre_per_million_autosomal=sparse_count/data$autosomal_reads*1e6)
  second <- data.frame(lib=id,unmapped_records=all_unmapped,cre_unmapped=dense_count,
    cre_mapped_control=sum(negatives$dense),autosomal_mapped=data$autosomal_reads,chrY_mapped=data$chrY_reads,
    per_M_autosomal=dense_count/data$autosomal_reads*1e6,per_M_unmapped=dense_count/all_unmapped*1e6,
    per_k_chrY=dense_count/data$chrY_reads*1e3)
  list(initial=first,verification=second,hits=hits)
}
result <- parallel::mclapply(seq_len(nrow(atac)),function(i) one_library(atac[i,]),
                            mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(atac$lib[bad[1]]," ",result[[bad[1]]])
combine <- function(key) do.call(rbind,lapply(result,"[[",key))
first <- combine("initial")
second <- combine("verification")
write_precise(first,file.path(out,"flox_cre_atac.tsv"))
write_precise(second,file.path(out,"cre_recount.tsv"))
write_precise(combine("hits"),file.path(out,"cre_hits.tsv"))

# 4. Compare the first mutant with the five others, retaining each
# denominator separately. High chrY depth does not imply more Cre DNA.
tests <- c("per_M_autosomal","per_M_unmapped","per_k_chrY")
rates <- do.call(rbind,lapply(tests,function(measure) {
  one <- second[[measure]][second$lib=="ATACmut1"]
  others <- second[[measure]][second$lib %in% paste0("ATACmut",2:6)]
  data.frame(measure,mut1=one,ref_median=median(others),low=min(others),high=max(others),
             relative=one/median(others))
}))
print(rates)
write_precise(rates,file.path(out,"cre_normalization.tsv"))
cat("Saved both read definitions in",out,"\n")
