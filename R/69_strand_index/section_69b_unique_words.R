# 69_strand_index/section_69b_unique_words.R
# Which autosomal strands remain unique after C and T become indistinguishable?
# Unit: an oriented, converted 40-mer with the central TG fixed.
# Inputs: 69a candidate keys, 04a major FASTA and chromosome hashes.
# Outputs: 69_strand_index/unique40.rds and tables/{competitors,uniqueness}.tsv
# Working directory: research/R
# Rscript 69_strand_index/section_69b_unique_words.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("69_strand_index/converted_words.R")
root <- "69_strand_index"
tables <- file.path(root,"tables")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
hashes <- read.delim("04_reference/tables/sequence.tsv")
sizes <- read.delim(file.path(tables,"cpg_words.tsv"))
auto <- paste0("chr",1:19)
all_chr <- c(auto,"chrX","chrY","chrM")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
setDTthreads(1L)

# 1. Identical converted keys from two autosomal CpGs already
# rule out both targets. Remove both copies, on either strand.
all_keys <- rbindlist(lapply(auto,function(chr)
      readRDS(file.path(root,"candidates",paste0(chr,".rds")))))
stopifnot(nrow(all_keys)==sum(sizes$candidates))
setkey(all_keys,left,right)
duplicate <- duplicated(all_keys,by=key(all_keys)) | duplicated(all_keys,by=key(all_keys),fromLast=TRUE)
candidates <- all_keys[!duplicate]
cat(nrow(all_keys),"strand positions,",nrow(candidates),"with no second autosomal CG match\n")
print(head(all_keys[which(duplicate)[1:6]]))
stopifnot(identical(key(candidates),c("left","right")))

# 2. Test every competing TG. Reverse-strand TG appears as CA in
# forward coordinates. X, Y and M also contribute CGs on both strands,
# even though their own positions are never analysis targets.
competing_loci <- function(chr) {
  sequence <- read_mm10_bytes(fasta,chr)
  stopifnot(paste0(openssl::sha256(sequence))==hashes$sha_full[match(chr,hashes$chrom)])
  text <- rawToChar(sequence)
  eligible <- function(pair) {
    p <- as.integer(gregexpr(pair,text,fixed=TRUE,useBytes=TRUE)[[1]])
    p[p>19L & p+20L<=length(sequence)]
  }
  extra <- if (!chr %in% auto) eligible("CG") else integer()
  by_strand <- lapply(0:1,function(strand) {
    reverse <- strand==1L
    other <- eligible(if (reverse) "CA" else "TG")
    center <- c(other,extra)
    digits <- digits40(sequence,reverse)
    # Split by position only to bound memory. Selecting a target
    # requires zero competitors over both strands of all chromosomes.
    conflicts <- lapply(seq(1L,length(center),by=1200000L),function(j) {
      i <- j:min(j+1199999L,length(center))
      pair <- converted_pair(digits,center[i],reverse)
      candidates[pair,on=.(left,right),which=TRUE,nomatch=0L]
    })
    matches <- unlist(conflicts,use.names=FALSE)
    qc <- data.frame(chrom=chr,strand,tg=length(other),extra_cg=length(extra),
                     competing_hits=length(matches),targets=length(unique(matches)))
    list(qc=qc,remove=unique(matches))
  })
  cat(chr,"matched",sum(vapply(by_strand,function(s) s$qc$competing_hits,0L)),"non-target words\n")
  list(qc=rbindlist(lapply(by_strand,"[[","qc")),remove=unique(c(by_strand[[1]]$remove,by_strand[[2]]$remove)))
}
conflicts <- parallel::mclapply(all_chr,competing_loci,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(conflicts,is.list,TRUE))
if (length(bad)) stop(all_chr[bad[1]]," ",conflicts[[bad[1]]])
rejected <- unique(unlist(lapply(conflicts,"[[","remove"),use.names=FALSE))
words <- candidates[-rejected]
setkey(words,left,right)
stopifnot(!anyDuplicated(words,by=key(words)))
write_precise(rbindlist(lapply(conflicts,"[[","qc")),file.path(tables,"competitors.tsv"))

# 3. Count losses at each step before passing the unique index to
# the read mapper. Original hash-table order has no bearing on a match.
summary <- data.frame(chrom=auto,complete=sizes$candidates,
     singleton_cg=tabulate(candidates$chrom,19L),unique_40=tabulate(words$chrom,19L))
print(summary)
write_precise(summary,file.path(tables,"uniqueness.tsv"))
saveRDS(words,file.path(root,"unique40.rds"),compress=FALSE)
cat(nrow(words),"unique oriented words in",root,"\n")
