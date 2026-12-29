# 64_atac/section_64s_processing.R
# Which processing steps could distort the apparent ATAC gain excess?
# Unit    An alignment library, original fragment length or FastQC position bin.
# Inputs  64a alignments, 64d fragment lengths, 64e MACS2, 64g depth, lab FastQC and Bowtie2
#         logs, and the 66p vector-junction counts.
# Outputs 64_atac/tables/{adapter,fragment_modes,index_components,processing}.tsv.
# From research/R in mariner_env run   Rscript 64_atac/section_64s_processing.R

source("shared/precision.R")
out <- "64_atac/tables"
lab <- Sys.getenv("ATAC_LAB","/data/rs_256")
samples <- read.delim(file.path(out,"libraries.tsv"))
sizes <- read.delim(file.path(out,"libsizes.tsv"))
qc <- read.delim(file.path(out,"read_qc.tsv"))
histogram <- read.delim(file.path(out,"fragment_lengths.tsv.gz"))
macs <- read.delim(file.path(out,"macs_support.tsv"))
junctions <- subset(read.delim("66_noncg/tables/puc19_summary.tsv"),assay=="ATAC")
stopifnot(identical(samples$library,sizes$library),identical(samples$library,qc$library),
          identical(samples$library,junctions$sample),all(qc$input_pairs==junctions$pairs))
data.table::setDTthreads(1L)

# 1. The adapter file named in the methods differs from the one
# visible in FastQC. Read the archived pre- and post-trim curves
# for the first March control. These are percentages, not counts.
base <- "250310_ATAC_N702_N501_BAP1_MATH1_Ctr1_P100_S1_L006"
archives <- c(raw=file.path(lab,"atac_fastq/fastQC_reports",paste0(base,"_R1_001_fastqc.zip")),
   trimmed=file.path(lab,"atac_workdir/fastqc_trimmed_output",paste0(base,"_1.paired_fastqc.zip")))
adapter <- function(name) {
  path <- archives[[name]]
  files <- unzip(path,list=TRUE)
  member <- files[endsWith(files$Name,"fastqc_data.txt"),]
  stopifnot(nrow(member)==1L)
  stream <- unz(path,member$Name,open="rb")
  on.exit(close(stream))
  text <- rawToChar(readBin(stream,what="raw",n=member$Length))
  x <- strsplit(text,"\n",fixed=TRUE)[[1L]]
  start <- grep("^>>Adapter Content",x)
  end <- which(x==">>END_MODULE" & seq_along(x)>start)[1]
  d <- read.delim(text=paste(x[(start+1L):(end-1L)],collapse="\n"),
                  check.names=FALSE,comment.char="")
  data.frame(stage=name,position=d[[1L]],nextera_pct=d[["Nextera Transposase Sequence"]])
}
curve <- do.call(rbind,lapply(names(archives),adapter))
print(aggregate(nextera_pct~stage,curve,max))
write_precise(curve,file.path(out,"adapter.tsv"))

# 2. A rule affecting 42 bp fragments should leave a local edge.
# Retain each count at 36–48 bp and compare position 42 with both
# neighbors. The global mode is taken over the entire histogram.
modes <- lapply(samples$library,function(id) {
  n <- histogram[[id]]
  observed <- histogram$span
  use <- match(36:48,observed)
  stopifnot(!anyNA(use))
  middle <- n[observed==42]
  expected <- mean(n[observed %in% c(41,43)])
  field <- paste0("span",36:48)
  data.frame(library=id,mode=observed[which.max(n)],ratio42=middle/expected,
             as.data.frame(as.list(setNames(n[use],field))))
})
lengths <- do.call(rbind,modes)
print(lengths[1:3])
write_precise(lengths,file.path(out,"fragment_modes.tsv"))

# 3. Split mapped records into chromosome classes, plus unmapped
# records, using the index with no MAPQ cutoff. A mapped read may
# belong to a nonconcordant pair. Keep both denominators.
components <- lapply(seq_len(nrow(samples)),function(i) {
  d <- Rsamtools::idxstatsBam(samples$bam[i])
  mapped <- sum(d$mapped)
  count <- function(name) sum(d$mapped[d$seqnames %in% name])
  m <- count("chrM")
  auto <- count(paste0("chr",1:19))
  x <- count("chrX")
  y <- count("chrY")
  data.frame(library=samples$library[i],mapped,chrM=m,share=m/mapped,
     autosomal=auto,chrX=x,chrY=y,other=mapped-auto-m-x-y,unmapped=sum(d$unmapped))
})
components <- do.call(rbind,components)
print(components)
write_precise(components,file.path(out,"index_components.tsv"))
stopifnot(all(components$mapped==qc$mapped),all(components$unmapped==qc$unmapped))
logs <- file.path(lab,"atac_workdir/logs",paste0(samples$library,".bowtie2"))
concordance <- do.call(rbind,lapply(logs,function(path) {
  log <- trimws(readLines(path))
  count <- function(text) as.numeric(sub(" .*","",grep(text,log,value=TRUE)))
  data.frame(input=count("reads; of these"),none=count("[)] aligned concordantly 0 times"),
            one=count("aligned concordantly exactly 1 time"),many=count("aligned concordantly >1 times"))
}))
stopifnot(all(concordance$input==qc$input_pairs),all(rowSums(concordance[-1])==concordance$input))

# 4. Compare a whole-library vector-junction total with the weakest
# local MACS2 pileup. These scales are different. A total of 13 pairs
# dispersed over the genome cannot be interpreted as 13 aligned
# fragments at one peak. The mate and Cre tests address location.
result <- data.frame(library=samples$library,date=samples$date,genotype=samples$genotype,
  concordance,nonconcordant_pct=100*concordance$none/concordance$input,
  mitochondrial_q15=sizes$reads_q15_chrM/sizes$reads_q15_all,
  nonproper_q15=1-sizes$reads_q15_proper_all/sizes$reads_q15_all,
  vector_junction_pairs=junctions$junction20,macs_min=macs$pileup_min[match(samples$library,macs$library)],
  macs_p01=macs$pileup_p01[match(samples$library,macs$library)])
print(result)
write_precise(result,file.path(out,"processing.tsv"))
cat("Saved all trimming, length and chromosome-class summaries in",out,"\n")
