# 56_pilot/section_56pi09_nearby_words.R
# Could a nearby sequence explain as much as the sequence around the measured CpG?
# Unit: one mm10 dyad in the 56h panel and 18 flanking control words.
# Inputs: 56h paired_index.rds, 04a chromosome hashes and mm10 in BSgenome.
# Outputs: 56_pilot/tables/neighbor_words.rds and neighbor_availability.tsv.
# Working directory: research/R
# Rscript 56_pilot/section_56pi09_nearby_words.R

source("56_pilot/pilot_assays.R")
panel <- paired_panel()
reference <- read.delim("04_reference/tables/sequence.tsv")
distance <- c(8,12,16,21,30,45,60,100,200)
offsets <- as.integer(rbind(-distance,distance))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. The smallest displacement leaves adjacent eight-base windows with
# no overlap. Shift the lookup center, keep the actual six flanking bases
# and insert CG at the center as in 53e. The native center need not be CG.
words_along_chromosome <- function(chr) {
  sequence <- reference_bytes(chr)
  expected <- reference$sha_full[match(chr,reference$chrom)]
  stopifnot(identical(paste0(openssl::sha256(sequence)),expected))
  i <- which(panel$chrom==match(chr,autosomes))
  pos <- panel$pos[i]
  center <- word_code(sequence,pos)
  labels <- vapply(offsets,function(offset) word_code(sequence,pos+offset),integer(length(i)))
  colnames(labels) <- offsets
  stopifnot(all(center==panel$code[i]),all(labels[,"21"]==panel$shift[i]))
  if (chr=="chr19") print(head(cbind(pos,center,labels)))
  cat(chr,length(i),"centers with",sum(rowSums(labels<0)>0L),"incomplete controls\n")
  labels
}
by_chrom <- parallel::mclapply(autosomes,words_along_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chrom,is.matrix,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",by_chrom[[bad[1]]])
codes <- do.call(rbind,by_chrom)
stopifnot(all(diff(panel$chrom)>=0),nrow(codes)==length(panel$pos),all(codes[,"21"]==panel$shift))

# 2. Use the same complete positions for every distance. Check whether
# excluding a site with one unavailable word can affect the +21 comparison.
measured <- rowSums(codes<0)==0L
counts <- data.frame(offset=offsets,missing=colSums(codes<0),all_available=sum(measured))
print(counts)
saveRDS(codes,file.path(pilot_folder,"neighbor_words.rds"))
write_precise(counts,file.path(pilot_folder,"neighbor_availability.tsv"))
cat("Saved all 18 controls in",pilot_folder,"\n")
