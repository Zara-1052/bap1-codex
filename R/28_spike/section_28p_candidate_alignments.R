# 28_spike/section_28p_candidate_alignments.R
# Given each retained non-mouse candidate, what alignment score would
# it receive if mapped against the full mouse reference?
# Unit: one previously selected pair, or one previously mapped vector mate.
# Inputs: 28n registrations, original non-mouse and vector BAMs,
# full mm10 Bowtie2 index and 28o reconstructed reference indexes.
# Outputs: tables/input/ replay accounting. FASTQ and BAM files go
# to BAP1_SPIKE_REBUILD. No original BAM is modified.
# Working directory: research/R
# Rscript 28_spike/section_28p_candidate_alignments.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
raw <- file.path(work,"scratch/opus/spike/bam")
replay <- Sys.getenv("BAP1_SPIKE_REBUILD",file.path(Sys.getenv("TMPDIR",tempdir()),"spike_rebuilt"))
destination <- file.path(replay,"bam")
reads <- file.path(replay,"reads")
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
dir.create(reads,recursive=TRUE,showWarnings=FALSE)
out <- "28_spike/tables/input"
samples <- fread(file.path(out,"prefix_receipts.tsv"))
threads <- Sys.getenv("BAP1_SPIKE_THREADS","4")
mariner <- file.path(work,"environments/mariner_env/bin")
samtools <- shQuote(file.path(mariner,"samtools"))
bowtie2 <- shQuote(file.path(mariner,"bowtie2"))
mouse <- file.path(work,"reference_data/mm10_full/mm10")
targets <- c(cand_mm10=mouse,nonmouse=file.path(replay,"refs/nonmouse"),vectors=file.path(replay,"refs/vectors"))
stopifnot(all(file.exists(paste0(targets,".1.bt2"))))
pipe_checked <- function(cmd) {
  cat(cmd,"\n")
  status <- system2("bash",c("-o","pipefail","-c",shQuote(cmd)))
  if(status!=0L) stop("Read conversion or alignment failed, code ",status)
}
count_lines <- function(path) {
  n <- as.numeric(system2("wc",c("-l","<",shQuote(path)),stdout=TRUE))
  if (n%%4L!=0L) stop("Incomplete FASTQ record in ",path)
  n/4L
}

# 28p.1  Recover the candidate pairs in their original orientation ----
# All candidates survived the primary non-mouse pass. The deleted
# complete FASTQs preclude testing for missing candidates, trimming,
# or rebuilding the complete every-fourth-pair denominator from scratch.
report <- list()
for (lib in samples$library) {
  nonmouse <- file.path(raw,paste0(lib,".nonmouse.bam"))
  vector <- file.path(raw,paste0(lib,".vectors.bam"))
  collate <- file.path(reads,paste0(lib,".collate"))
  mate1 <- file.path(reads,paste0(lib,"_1.fq"))
  mate2 <- file.path(reads,paste0(lib,"_2.fq"))
  single <- file.path(reads,paste0(lib,".single.fq"))
  pipe_checked(paste(samtools,"collate -O -u",shQuote(nonmouse),shQuote(collate),"|",
       samtools,"fastq -F 0x900 -1",shQuote(mate1),"-2",shQuote(mate2),"-0 /dev/null -s /dev/null -n -"))
  n <- count_lines(mate1)
  stopifnot(n==count_lines(mate2),n==samples[library==lib,candidate_pairs])
  pipe_checked(paste(samtools,"fastq -F 0x900 -n",shQuote(vector),">",shQuote(single)))
  vector_reads <- count_lines(single)

  # 28p.2  Test the full mouse score on every candidate pair ----
  # This alignment allows a single mate to map and retains unaligned
  # records. The score floor for those records is applied in 28q.
  pair_input <- paste("-1",shQuote(mate1),"-2",shQuote(mate2))
  common <- paste(bowtie2,"-p",threads)
  cmd <- paste(common,"--very-sensitive --dovetail -I 10 -X 700 --phred33 -x",
                shQuote(targets[["cand_mm10"]]),pair_input)
  output <- file.path(destination,paste0(lib,".cand_mm10.bam"))
  pipe_checked(paste(cmd,"|",samtools,"view -b -o",shQuote(output),"-"))

  # 28p.3  Retest the positive alignments using the reconstructed indexes ----
  # Here the paired pass requires a concordant hit. The vector pass
  # is local and single-end. The BAM records alone contain only hits.
  cmd <- paste(common,"--dovetail --no-mixed --no-discordant --no-unal -I 10 -X 700 --phred33 -x",
               shQuote(targets[["nonmouse"]]),pair_input)
  output <- file.path(destination,paste0(lib,".nonmouse.bam"))
  pipe_checked(paste(cmd,"|",samtools,"view -b -o",shQuote(output),"-"))
  cmd <- paste(common,"--local --no-unal --phred33 -x",shQuote(targets[["vectors"]]),"-U",shQuote(single))
  output <- file.path(destination,paste0(lib,".vectors.bam"))
  pipe_checked(paste(cmd,"|",samtools,"view -b -o",shQuote(output),"-"))
  files <- file.path(destination,paste0(lib,".",names(targets),".bam"))
  report[[lib]] <- data.table(library=lib,role=names(targets),pairs=c(n,n,NA_integer_),
               mates=c(2*n,2*n,vector_reads),bytes=file.size(files),md5=unname(tools::md5sum(files)))
  cat(format(Sys.time()),lib,n,"candidate pairs and",vector_reads,"vector mates replayed\n")
}
replayed <- rbindlist(report)
write_precise(replayed,file.path(out,"replayed_alignments.tsv"))
print(replayed[,.(libraries=.N,mates=sum(mates)),by=role])
cat("Saved positive-input replay receipts in",out,"\n")
