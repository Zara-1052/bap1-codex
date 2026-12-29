# 29_raw/section_29u03_adult_alignment.R
# How would the original adult H3K27me3 FASTQs generate the paired tables?
# Unit    a local submitted read pair, optionally processed in numbered blocks
# Inputs  29u01 roster, mariner tools and matching local FASTQs if available
# Outputs 29_raw/tables/adult_sources/ read and index availability, and optional BAP1_ADULT_RUN fragment files
# From research/R in mariner_env run
# Rscript 29_raw/section_29u03_adult_alignment.R

library(data.table)
library(jsonlite)
setDTthreads(1L)
source("shared/formats.R")
source("29_raw/public_pairs.R")
out <- "29_raw/tables/adult_sources"
roster <- fread(file.path(out,"public_me3.tsv"),integer64="double")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
mariner <- file.path(work,"environments/mariner_env")
bin <- file.path(mariner,"bin")
index <- Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
input <- Sys.getenv("BAP1_FASTQ_ROOT")
destination <- Sys.getenv("BAP1_ADULT_RUN")
run_id <- Sys.getenv("BAP1_PUBLIC_ACCESSION","SRR37101551")
row <- roster[accession==run_id]
stopifnot(nrow(row)==1L)

# 29u03.1  Check the alignment reference and input names ----
# The original source mates are no longer in the working archive.
# This section reports the required files without requesting a
# download. The biological summary in 29u02 begins at retained pairs.
inspection <- system2(file.path(bin,"bowtie2-inspect"),c("--summary",shQuote(index)),stdout=TRUE)
targets <- fread(text=paste(grep("^Sequence-",inspection,value=TRUE),collapse="\n"),header=FALSE)
levels <- paste0("chr",c(1:19,"X","Y"))
chromosome <- match(targets$V2,levels)
reference <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
lengths <- reference$V2[match(levels,reference$V1)]
stopifnot(all(1:21 %in% chromosome),all(targets$V3[match(levels,targets$V2)]==lengths))
names <- paste0(row$label,"R",1:2,".fastq.gz")
whole <- run_id=="SRR37101551"
files <- file.path(input,names)
required <- data.table(source=names,bytes=c(row$size1,row$size2),md5=c(row$md51,row$md52),
                 single_process=whole,staged=nzchar(input) & file.exists(files))
print(required)
fwrite(required,file.path(out,paste0(run_id,"_availability.tsv")),sep="\t")
fwrite(targets,file.path(out,"index_sequences.tsv"),sep="\t")

# 29u03.2  Align one checked set of pairs, reading all consecutive mates ----
# For each proper autosomal pair use the two outer CIGAR-aware
# alignment boundaries and the smaller MAPQ in public_pairs.R.
first_name <- function(path) {
  handle <- gzfile(path,"rt")
  on.exit(close(handle))
  sub("/[12]$","",sub("[[:space:]].*$","",readLines(handle,n=1L)))
}
align <- function(a,b,decoder) {
  read1 <- first_name(a)
  read2 <- first_name(b)
  stopifnot(identical(read1,read2))
  if (!length(read1)) return(NULL)
  args <- c("-p",3L,"--dovetail","--phred33","--seed",1L,"-x",index,"-1",a,"-2",b)
  pipeline <- paste(shQuote(file.path(bin,"bowtie2")),paste(shQuote(args),collapse=" "),"|",shQuote(decoder),"-")
  stream <- pipe(paste("bash -o pipefail -c",shQuote(pipeline)),open="rb")
  on.exit(if (isOpen(stream)) close(stream))
  rows <- list()
  repeat {
    block <- alignment_block(stream)
    if (nrow(block$reads))
      rows[[length(rows)+1L]] <- adult_pairs(block$reads,chromosome,lengths,whole)
    if (block$last) break
  }
  status <- close(stream)
  on.exit(NULL)
  if (length(status) && status!=0L) stop("Alignment or decoding failed in ",a)
  list(fragments=rbindlist(lapply(rows,"[[","fragments")),totals=colSums(do.call(rbind,lapply(rows,"[[","totals"))))
}

# 29u03.3  Keep the one-library and split-processing routes distinct ----
# The later seven libraries were split by fastp using 12 million
# lines per output. The two worker threads may produce unequal
# final blocks. Count the actual reads and preserve each receipt.
if (!nzchar(input) || !nzchar(destination)) {
  cat("Read files not staged for processing. No trimming or realignment. Continue with 29u02.\n")
} else {
  stopifnot(all(file.exists(files)),all(file.size(files)==c(row$size1,row$size2)),
       all(unname(tools::md5sum(files))==c(row$md51,row$md52)),identical(first_name(files[1]),first_name(files[2])))
  folder <- file.path(destination,run_id)
  if (dir.exists(folder)) stop("Set BAP1_ADULT_RUN to a fresh destination")
  dir.create(folder,recursive=TRUE)
  trimmed <- file.path(folder,paste0("trim",1:2,".fq.gz"))
  report <- file.path(folder,"fastp.json")
  args <- c("-i",files[1],"-I",files[2],"-o",trimmed[1],"-O",trimmed[2],
       "--thread",2L,"--length_required",20L,"--detect_adapter_for_pe","--trim_poly_g","--compression",1L)
  if (!whole) args <- c(args,"--split_by_lines",12000000L)
  args <- c(args,"--json",report,"--html",file.path(folder,"fastp.html"))
  stopifnot(system2(file.path(bin,"fastp"),shQuote(args))==0L)
  qc <- fromJSON(report)$summary
  stopifnot(qc$before_filtering$total_reads==2*row$reads,qc$before_filtering$total_bases==row$bases,
            qc$after_filtering$total_reads%%2L==0L)
  chunks <- function(i) if (whole) trimmed[i] else sort(Sys.glob(file.path(folder,paste0("*.trim",i,".fq.gz"))))
  a <- chunks(1L)
  b <- chunks(2L)
  stopifnot(length(a)>0,identical(sub("trim1","trim2",basename(a),fixed=TRUE),basename(b)))
  decoder <- compile_bam_reader(mariner)
  fits <- Filter(Negate(is.null),Map(function(x,y)align(x,y,decoder),a,b))
  total <- colSums(do.call(rbind,lapply(fits,"[[","totals")))
  x <- rbindlist(lapply(fits,"[[","fragments"))
  setorder(x,ch,left,span,mapq,fwd_r1)
  stopifnot(total["all_pairs"]*2==qc$after_filtering$total_reads,total["autosomes"]==nrow(x),
            total["mapq30"]==sum(x$mapq>=30L))
  print(total)
  write_adult_pairs(x,file.path(folder,paste0(run_id,".parquet")))
  fwrite(as.data.table(do.call(rbind,lapply(fits,"[[","totals"))),file.path(folder,"chunks.tsv"),sep="\t")
  cat("Saved paired measurements for",run_id,"under",folder,"\n")
}
