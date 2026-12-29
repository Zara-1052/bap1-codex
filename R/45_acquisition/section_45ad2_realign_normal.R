# 45_acquisition/section_45ad2_realign_normal.R
# Can identical normal reads be carried through both assemblies?
# Unit: one normalized SRA object, one shared trim, two assembly-specific alignments.
# Inputs: 45ad sample metadata, local <run>.sra files, both Bowtie2 indices.
# Outputs: 45_acquisition/normal/fresh/<run>/{lab,full}.parquet and chunk records.
# Working directory: research/R
# Rscript 45_acquisition/section_45ad2_realign_normal.R
# Optional upstream reconstruction. The original archives were removed.

suppressPackageStartupMessages(library(data.table))
source("10_rna/split_spots.R")
source("20_fragments/mate_table.R")
source("shared/formats.R")
normal <- "45_acquisition/normal"
metadata <- file.path(normal,"H3K4me3_metadata.tsv")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archives <- Sys.getenv("BAP1_PARMAR_SRA",file.path(work,"scratch/acquisition/normal"))
output <- file.path(normal,"fresh")
samples <- read.delim(metadata,na.strings="NA")
samples$input <- file.path(archives,paste0(samples$run_accession,".sra"))
threads <- 3L
mariner <- file.path(work,"environments/mariner_env")
bin <- file.path(mariner,"bin")
indices <- c(lab=Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),
             full=file.path(work,"reference_data/mm10_full/mm10"))
mm10 <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
print(samples[c("run_accession","spots","input")])
available <- file.exists(samples$input)
cat(sum(available),"local run archives available\n")

# 1. Match the original SRA object by size and checksum. A single fastp
# run supplies all input chunks to both aligners. No downloads are made.
trim_pairs <- function(s,folder) {
  stopifnot(file.size(s$input)==s$bytes,unname(tools::md5sum(s$input))==s$md5)
  Sys.setenv(NCBI_SETTINGS=file.path(normalizePath(folder),"ncbi_settings"))
  mates <- file.path(folder,paste0("in",1:2,".fq.gz"))
  split_spots_to_fastq(s$input,mates,s$spots)
  trimmed <- file.path(folder,paste0("trim",1:2,".fq.gz"))
  report <- file.path(folder,"fastp.json")
  args <- c("-i",mates[1],"-I",mates[2],"-o",trimmed[1],"-O",trimmed[2],
            "--thread",min(4L,threads),"--length_required",20,"--detect_adapter_for_pe",
            "--trim_poly_g","--compression",1,"--split_by_lines",12000000,
            "--json",report,"--html",file.path(folder,"fastp.html"))
  stopifnot(system2(file.path(bin,"fastp"),shQuote(args))==0L)
  qc <- jsonlite::fromJSON(report)$summary
  stopifnot(qc$before_filtering$total_reads==s$spots*2,qc$before_filtering$total_bases==s$bases)
  left <- sort(Sys.glob(file.path(folder,"*.trim1.fq.gz")))
  right <- sort(Sys.glob(file.path(folder,"*.trim2.fq.gz")))
  stopifnot(length(left)>0L,identical(sub("trim1","trim2",left,fixed=TRUE),right))
  files <- c(left,right)
  hashes <- vapply(files,function(f) digest::digest(file=f,algo="sha256"),"")
  fwrite(data.frame(files,hashes),file.path(folder,"trimmed.tsv"),sep="\t")
  list(left=left,right=right,filtered=qc$after_filtering$total_reads/2,hashes=hashes)
}
has_reads <- function(path) {
  con <- gzfile(path,"rb")
  on.exit(close(con))
  length(readBin(con,"raw",1L))>0
}

# 2. Bowtie2 supplies alignments and samtools encodes them. Chapter
# 20b defines the orientation, proper-pair, span and MAPQ rules in R.
align_pairs <- function(chunk,assembly,folder,decoder) {
  target <- file.path(folder,assembly)
  dir.create(target)
  parts <- list()
  for (i in seq_along(chunk$left)) {
    mates <- c(chunk$left[i],chunk$right[i])
    hashes <- vapply(mates,function(f) digest::digest(file=f,algo="sha256"),"")
    stopifnot(all(hashes==chunk$hashes[mates]),has_reads(mates[1])==has_reads(mates[2]))
    if (!has_reads(mates[1])) next
    bam <- file.path(target,sprintf("%04d.bam",i))
    settings <- c("-p",threads,"--dovetail","--phred33","--seed",1,"-x",indices[assembly],
                  "-1",mates[1],"-2",mates[2])
    command <- paste(shQuote(file.path(bin,"bowtie2")),paste(shQuote(settings),collapse=" "),
                     "|",shQuote(file.path(bin,"samtools")),"view -b -o",shQuote(bam),"-")
    cat(command,"\n")
    stopifnot(system2("bash",c("-o","pipefail","-c",shQuote(command)))==0L)
    parts[[length(parts)+1L]] <- read_fragment_pairs(bam,"unsorted",file.path(bin,"samtools"),decoder,mm10)
  }
  read_counts <- do.call(rbind,lapply(parts,"[[","counts"))
  totals <- colSums(read_counts)
  pairs <- rbindlist(lapply(parts,"[[","fragments"))
  setorder(pairs,ch,left,span,mapq,fwd_r1)
  stopifnot(totals["all_pairs"]==chunk$filtered,nrow(pairs)==totals["autosomes"],
            sum(pairs$mapq>=30L)==totals["mapq30"])
  fwrite(as.data.table(read_counts),file.path(target,"counts.tsv"),sep="\t")
  fields <- c("ch","left","span","mapq","fwd_r1")
  write_fragment_file(pairs[,..fields],file.path(folder,paste0(assembly,".parquet")))
  totals
}
if (any(available)) {
  decoder <- compile_bam_reader(mariner)
  for (i in which(available)) {
    folder <- file.path(output,samples$run_accession[i])
    if (dir.exists(folder)) stop("Choose a new destination for ",samples$run_accession[i])
    dir.create(folder,recursive=TRUE)
    chunk <- trim_pairs(samples[i, ],folder)
    for (assembly in names(indices)) print(align_pairs(chunk,assembly,folder,decoder))
  }
} else cat("No new alignment. Start with 45ad for retained fragment measurements.\n")
