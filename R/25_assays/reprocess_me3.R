# 25_assays/reprocess_me3.R
# How were the adult public H3K27me3 pairs and P12 prefix comparison aligned?
# Unit: a FASTQ pair. Use a whole library for adult, first 2M spots for P12.
# Inputs: 20a public registry and locally staged original paired FASTQs.
# Outputs: new BAM, trim report and measurement tables under BAP1_ME3_RUN.
# Working directory: research/R
# Rscript 25_assays/reprocess_me3.R
# Optional upstream reconstruction. No raw downloads are performed.

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("20_fragments/mate_table.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
input <- Sys.getenv("BAP1_FASTQ_ROOT")
out <- Sys.getenv("BAP1_ME3_RUN")
run <- Sys.getenv("BAP1_PUBLIC_ACCESSION","SRR37101551")
mariner <- file.path(work,"environments/mariner_env")
bin <- file.path(mariner,"bin")
index <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"
mm10 <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
metadata <- fread("20_fragments/tables/public_metadata.tsv",integer64="double")
chosen <- metadata[run_accession==run]
early <- chosen$public_name %in% c("H3K27me3EarlyCtrl1","H3K27me3EarlyMut1")
stopifnot(nrow(chosen)==1L,early | startsWith(chosen$public_name,"H3K27me3Late"),
          chosen$library_layout=="PAIRED",chosen$tissue=="cerebellum",
          grepl("CUT&RUN",chosen$comment,fixed=TRUE))
files <- c(chosen$filename1,chosen$filename2)
stopifnot(all(files==paste0(chosen$public_name,"R",1:2,".fastq.gz")))
print(chosen[,.(public_name,run_accession,spots,bases,filename1,filename2)])
threads <- if(early) 4L else 6L

# The early audit numbered the original FASTQ spots from 1 to 2,000,000
# in each file *before* trimming. These names also occur in the lab BAM.
first_spots <- function(path,destination,n,srr) {
  from <- gzfile(path,"rt")
  to <- file(destination,"wt")
  on.exit({close(from);close(to)})
  for (i in seq.int(1L,n,by=50000L)) {
    rows <- i:min(n,i+49999L)
    lines <- readLines(from,n=4L*length(rows))
    stopifnot(length(lines)==4L*length(rows))
    x <- seq.int(1L,length(lines),by=4L)
    stopifnot(all(startsWith(lines[x],"@")),all(startsWith(lines[x+2L],"+")))
    lines[x] <- paste0("@",srr,".",rows)
    lines[x+2L] <- "+"
    writeLines(lines,to)
  }
}
if (!nzchar(input) || !nzchar(out)) {
  cat("Stage the registered FASTQs and choose a new output directory to rerun alignment.\n")
} else {
  paths <- file.path(input,files)
  stopifnot(all(file.size(paths)==c(chosen$size1,chosen$size2)),
            all(unname(tools::md5sum(paths))==c(chosen$md51,chosen$md52)))
  folder <- file.path(out,run)
  if (dir.exists(folder)) stop("Choose a fresh BAP1_ME3_RUN for ",run)
  dir.create(folder,recursive=TRUE)
  if (early) {
    for (i in 1:2) {
      dest <- file.path(folder,paste0("spots",i,".fq"))
      first_spots(paths[i],dest,2000000L,run)
      paths[i] <- dest
    }
  }
  # This alignment uses one fastp run and one unsplit Bowtie call.
  # The 20c adult H2AK119ub route splits into chunks instead.
  trimmed <- file.path(folder,paste0("trim",1:2,if(early)".fq" else ".fq.gz"))
  fastp <- c("-i",paths[1],"-I",paths[2],"-o",trimmed[1],"-O",trimmed[2],
             "--thread",min(4L,threads),"--length_required","20","--detect_adapter_for_pe",
             "--trim_poly_g",if(!early)c("--compression","1"),"--json",file.path(folder,"fastp.json"),
             "--html",file.path(folder,"fastp.html"))
  stopifnot(system2(file.path(bin,"fastp"),shQuote(fastp))==0L)
  qc <- jsonlite::fromJSON(file.path(folder,"fastp.json"))$summary
  if (early) stopifnot(qc$before_filtering$total_reads==4000000L) else
    stopifnot(qc$before_filtering$total_reads==2*chosen$spots,qc$before_filtering$total_bases==chosen$bases)
  bam <- file.path(folder,"aligned.bam")
  bowtie <- c("-p",threads,"--dovetail","--phred33","--seed",1L,"-x",index,
              "-1",trimmed[1],"-2",trimmed[2])
  cmd <- paste(shQuote(file.path(bin,"bowtie2")),paste(shQuote(bowtie),collapse=" "),
               "2>",shQuote(file.path(folder,"bowtie2.log")),"|",shQuote(file.path(bin,"samtools")),
               "view -b",if(early)"" else "-1","-o",shQuote(bam),"-")
  stopifnot(system2("bash",c("-o","pipefail","-c",shQuote(cmd)))==0L)
  decoder <- compile_bam_reader(mariner)
  result <- read_fragment_pairs(bam,"unsorted",file.path(bin,"samtools"),decoder,mm10)
  stopifnot(2*result$counts["all_pairs"]==qc$after_filtering$total_reads)
  write_fragment_file(result$fragments,file.path(folder,paste0(run,".parquet")))
  fwrite(as.data.table(as.list(result$counts)),file.path(folder,"counts.tsv"),sep="\t")
  print(result$counts)
}
