# 28_spike/section_28p2_prefixes.R
# How were the original leading pairs and the mouse subsample chosen?
# Unit: one synchronized FASTQ pair in input order.
# Inputs: 28n registrations, 28o indexes and restored local FASTQs.
# Outputs: tables/input/prefix_availability.tsv and, only for restored
# libraries, prefix and mapping files under BAP1_SPIKE_REBUILD.
# Working directory: research/R
# Rscript 28_spike/section_28p2_prefixes.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_spike/trimmed_pairs.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
root <- file.path(work,"scratch/opus/spike")
replay <- Sys.getenv("BAP1_SPIKE_REBUILD",file.path(Sys.getenv("TMPDIR",tempdir()),"spike_rebuilt"))
local <- Sys.getenv("BAP1_SPIKE_FASTQ",file.path(root,"fastq"))
out <- "28_spike/tables/input"
bin <- file.path(work,"environments/mariner_env/bin")
mouse <- file.path(work,"reference_data/mm10_full/mm10")
adapter <- file.path(root,"refs/lab_Truseq3.PE.fa")
threads <- Sys.getenv("BAP1_SPIKE_THREADS","4")
panel <- fread(file.path(out,"libraries.tsv"),na.strings="NA")
selected <- Sys.getenv("BAP1_SPIKE_LIBRARY")
if (nzchar(selected)) panel <- panel[library==selected]
stopifnot(nrow(panel)>0L)

# 28p2.1  Accept complete local mate files, never the stalled partial pair ----
# Expected files are named <library>_R1.fastq and <library>_R2.fastq.
# The same names ending .gz may be used for full submitter files.
# A local .sra is an alternative only for the documented SRA route.
# The original acquisition and incomplete range requests are documented
# in the chapter. This section makes no network requests.
availability <- runs <- list()
for (lib in panel$library) {
  meta <- panel[library==lib]
  names <- file.path(local,paste0(lib,"_R",1:2,".fastq"))
  if (all(file.exists(paste0(names,".gz")))) names <- paste0(names,".gz")
  object <- file.path(local,paste0(meta$run,".sra"))
  available <- all(file.exists(names))
  use_sra <- !available && file.exists(object) && meta$read_source=="sra_normalized"
  availability[[lib]] <- data.table(library=lib,run=meta$run,fastq=available,normalized=use_sra,
                      planned_pairs=meta$prefix,retained_bam=file.exists(file.path(root,"bam",paste0(lib,".nonmouse.bam"))))
  if(!available && !use_sra) next
  destination <- file.path(replay,"prefixes",lib)
  dir.create(destination,showWarnings=FALSE,recursive=TRUE)
  if (use_sra) {
    routes <- fread(file.path(out,"normalized_routes.tsv"))
    expected <- routes[run==meta$run,sra_md5]
    stopifnot(identical(unname(tools::md5sum(object)),expected))
    dump <- Sys.getenv("BAP1_FASTQ_DUMP","/home/ubuntu/miniconda3/envs/te_analysis/bin/fastq-dump")
    args <- c("--split-files","-X",meta$prefix,"--defline-seq",shQuote("@$ac.$si $sn/$ri"),
      "--defline-qual",shQuote("+"),"-O",shQuote(destination),shQuote(object))
    if (system2(dump,args,env=paste0("HOME=",shQuote(destination)))!=0L) stop("Local spot extraction failed for ",lib)
    names <- file.path(destination,paste0(meta$run,"_",1:2,".fastq"))
  }

  # 28p2.2  Validate all 4M mate names before trimming ----
  # Write complete four-line records. Discard the unpaired output from
  # subsequent analyses without deleting the evidence of the trim.
  prefix <- file.path(destination,paste0("head_",1:2,".fq"))
  counts <- read_prefix(names,prefix,limit=meta$prefix)
  trimmed <- file.path(destination,paste0("trimmed_",1:2,".fq"))
  single <- file.path(destination,paste0("unpaired_",1:2,".fq"))
  args <- c("PE","-threads",threads,"-phred33",shQuote(prefix),shQuote(c(rbind(trimmed,single))),
        shQuote(paste0("ILLUMINACLIP:",adapter,":2:15:4:4:true")),
        "LEADING:20","TRAILING:20","SLIDINGWINDOW:4:15","MINLEN:25")
  if(system2(file.path(bin,"trimmomatic"),args)!=0L) stop("Trimming failed for ",lib)

  # 28p2.3  Recover the exact denominator sampling unit ----
  # The mouse denominator subsamples after trimming. The full trimmed
  # mates still enter both the non-mouse and vector alignments.
  subset <- file.path(destination,paste0("every_fourth_",1:2,".fq"))
  sampled <- read_prefix(trimmed,subset,stride=4L)
  stopifnot(sampled$selected==ceiling(sampled$pairs/4))
  map_trimmed(trimmed,subset,file.path(replay,"refs"),mouse,lib,destination,bin,threads)
  runs[[lib]] <- cbind(library=lib,counts,trimmed=sampled$pairs,subsampled=sampled$selected)
}
availability <- rbindlist(availability)
print(availability[, .N,by=.(fastq,normalized,retained_bam)])
write_precise(availability,file.path(out,"prefix_availability.tsv"))
if(length(runs)) write_precise(rbindlist(runs),file.path(out,"restored_prefixes.tsv"))
cat(length(runs),"original prefixes processed. See",out,"for individual availability.\n")
