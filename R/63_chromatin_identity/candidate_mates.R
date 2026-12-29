# 63_chromatin_identity/candidate_mates.R
# Local SAM records can include soft clipping, a reverse-oriented
# sequence and a missing mate. Restore FASTQ orientation before trimming.
candidate_mates <- function(path,adapter="AGATCGGAAGAGC") {
  lines <- readLines(path)
  data <- strsplit(lines[!startsWith(lines,"@")],"\t",fixed=TRUE)
  sam <- as.data.frame(t(vapply(data,function(x) x[1:11],character(11))))
  names(sam) <- c("name","flag","chrom","pos","mapq","cigar","mate","mpos","tlen","seq","qual")
  sam$flag <- as.integer(sam$flag)
  sam$mapq <- as.integer(sam$mapq)
  # Ignore secondary and supplementary hits but retain the original
  # read name order. Unmapped mates do not appear with --no-unal.
  sam <- sam[bitwAnd(sam$flag,2304L)==0L,]
  rev <- bitwAnd(sam$flag,16L)>0L
  sam$seq[rev] <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(sam$seq[rev])))
  sam$qual[rev] <- as.character(Biostrings::reverse(Biostrings::BStringSet(sam$qual[rev])))
  stopifnot(all(nchar(sam$seq)==nchar(sam$qual)))
  aligned <- GenomicAlignments::cigarWidthAlongQuerySpace(sam$cigar,after.soft.clipping=TRUE)
  on_cre <- sam$chrom=="cre" & bitwAnd(sam$flag,4L)==0L
  cre_signal <- on_cre & sam$mapq>=10L & aligned>=50L
  end <- regexpr(adapter,sam$seq,fixed=TRUE)-1L
  sam$kept_bp <- ifelse(end<0L,nchar(sam$seq),end)
  is_first <- bitwAnd(sam$flag,64L)>0L
  if (anyDuplicated(data.frame(sam$name,is_first))) stop("Multiple primary hits in ",path)
  names <- unique(sam$name)
  first <- which(is_first)[match(names,sam$name[is_first])]
  second <- which(!is_first)[match(names,sam$name[!is_first])]
  both <- !is.na(first) & !is.na(second)
  lane <- sub("^[^:]+:[^:]+:([^:]+:[^:]+):.*","\\1",names)
  pairs <- data.frame(name=names,lane=lane,first=first,second=second,both=both,
                      bp_1=sam$kept_bp[first],bp_2=sam$kept_bp[second],
                      cre=names %in% sam$name[cre_signal],cre_any=names %in% sam$name[on_cre])
  pairs$use <- both & pairs$bp_1>=20L & pairs$bp_2>=20L
  list(reads=sam,pairs=pairs)
}

# Write one FASTQ for each mate of selected names in matched order.
paired_files <- function(result,prefix,trim=TRUE) {
  pairs <- result$pairs
  pairs <- pairs[if (trim) pairs$use else pairs$both,]
  for (mate in c("first","second")) {
    reads <- result$reads[pairs[[mate]],]
    stopifnot(identical(reads$name,pairs$name))
    bp <- if (trim) reads$kept_bp else nchar(reads$seq)
    lines <- rbind(paste0("@",pairs$name),substr(reads$seq,1L,bp),"+",substr(reads$qual,1L,bp))
    writeLines(as.vector(lines),paste0(prefix,if (mate=="first") "_R1.fq" else "_R2.fq"))
  }
}
