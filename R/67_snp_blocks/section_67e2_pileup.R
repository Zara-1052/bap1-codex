# 67_snp_blocks/section_67e2_pileup.R
# How much does the second alignment reader change support near Bap1?
# Unit    A base in one library at a supplied B6N-private SNP near Bap1.
# Inputs  67b libraries and 67e reference positions. Only site coordinates were supplied.
# Outputs 67_snp_blocks/tables/{position_pileups,subsample_lanes,site_position_totals}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67e2_pileup.R

source("shared/precision.R")
source("67_snp_blocks/pileup.R")
out <- "67_snp_blocks/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
sites <- read.delim(file.path(out,"retained_positions.tsv"))
folder <- tempdir()
data.table::setDTthreads(1L)
bed <- file.path(folder,"positions.bed")
write.table(data.frame(sites$chrom,sites$pos1-1L,sites$pos1),bed,col.names=FALSE,row.names=FALSE,
            quote=FALSE,sep="\t")

# 1. Use a fresh coordinate sort for the 24 subsamples. Check both
# record totals and the first 20,000 names. Some SRA-renamed records
# no longer carry an instrument, flowcell or lane.
lane_summary <- function(path,id) {
  stream <- Rsamtools::BamFile(path,yieldSize=20000L)
  open(stream)
  on.exit(close(stream))
  names <- Rsamtools::scanBam(stream,param=Rsamtools::ScanBamParam(what="qname"))[[1]]$qname
  stopifnot(length(names)==20000L)
  prefix <- sub("^(([^:]+:){3}[^:]+):.*","\\1",names,perl=TRUE)
  labels <- table(prefix)
  order <- order(-as.integer(labels),names(labels),method="radix")
  top <- head(order,3L)
  index <- system2("samtools",c("idxstats",path),stdout=TRUE)
  counts <- read.table(text=index)
  data.frame(lib=id,records=sum(counts[[3]])+sum(counts[[4]]),identities=length(labels),
     examples=paste0(names(labels)[top],"(",as.integer(labels[top]),")",collapse=" "))
}

# 2. Compared with 67e this reviewer did not collapse position
# duplicates. Samtools resolves overlaps and base qualities directly.
evidence <- lanes <- list()
for (i in seq_len(nrow(libraries))) {
  row <- libraries[i,]
  path <- coordinate_path(row,folder)
  if (!row$sorted) lanes[[row$lib]] <- lane_summary(path,row$lib)
  values <- pile_bases(path,bed,"chr14:26000001-37000000")$counts
  stopifnot(all(values$pos1 %in% sites$pos1),!anyDuplicated(values$pos1))
  reads <- matrix(0L,nrow=nrow(sites),ncol=4L,dimnames=list(NULL,c("A","C","G","T")))
  if (nrow(values)) reads[match(values$pos1,sites$pos1),] <- as.matrix(values[colnames(reads)])
  ref <- reads[cbind(seq_len(nrow(sites)),match(sites$ref_base,colnames(reads)))]
  evidence[[row$lib]] <- data.frame(lib=row$lib,genotype=row$genotype,sites,reads,
                                    ref,non_reference=rowSums(reads)-ref)
  cat(row$lib,sum(reads),"bases,",sum(ref),"reference\n")
}

# 3. The archived comparison used the five positions inside 28–35 Mb.
# Record all observed letters so third alleles remain visible without VCFs.
all <- do.call(rbind,evidence)
local <- subset(all,pos1>28000000L & pos1<=35000000L)
totals <- aggregate(cbind(non_reference,ref)~pos1+genotype,local,sum)
print(totals)
write_precise(all,file.path(out,"position_pileups.tsv"))
write_precise(do.call(rbind,lanes),file.path(out,"subsample_lanes.tsv"))
write_precise(totals,file.path(out,"site_position_totals.tsv"))
cat(nrow(all),"library and position comparisons saved in",out,"\n")
