# 59_masking/section_59d2_same_mates.R
# Did resumed alignment preserve the assigned specimen and filtered mates?
# Unit: a completed or interrupted FASTQ chunk and its recorded mapping.
# Inputs: the two 59d assembly receipts, earlier chunk logs, optional local filtered mates.
# Outputs: 59_masking/tables/worker_chunks.tsv and mapping_inputs.tsv
# Optional new alignments go to a fresh BAP1_MASK_ALIGNMENT.
# Working directory: research/R
# Rscript 59_masking/section_59d2_same_mates.R

suppressPackageStartupMessages(library(data.table))
source("59_masking/paired_reads.R")
source("59_masking/local_alignment.R")
source("shared/precision.R")
setDTthreads(1L)
library_table <- pair_roster()
log_root <- "../logs"
run <- Sys.getenv("BAP1_PUBLIC_ACCESSION","SRR37101563")
trim_root <- Sys.getenv("BAP1_TRIM_ROOT",file.path(work_root,"scratch/fragments"))
new <- Sys.getenv("BAP1_MASK_ALIGNMENT")
mariner <- file.path(work_root,"environments/mariner_env")
indexes <- c(lab=Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"),
             full=file.path(work_root,"reference_data/mm10_full/mm10"))
threads <- 4L

# 1. A later worker aligned a few chunks while an earlier worker
# was still running. Count only the verified receipts actually used,
# checking the chunk and trim hashes against the final collection.
records <- fread(file.path(mask_tables,"chunk_totals.tsv.gz"),colClasses=c(chunk="character"),
                 data.table=FALSE)
logs <- list.files(log_root,"^ub(63_last|66_last|75_last|75_bridge)_part[0-9]+[.]log$",full.names=TRUE)
inspect_chunk <- function(file) {
  lines <- readLines(file,warn=FALSE)
  label <- grep(" extra worker (lab|full) SRR",lines,value=TRUE)
  if (!length(label)) return(NULL)
  info <- strsplit(label," ",fixed=TRUE)[[1]]
  tag <- info[4]
  name <- info[5]
  row <- library_table[library_table$index==tag & library_table$run==name, ]
  stopifnot(nrow(row)==1L,info[6]==row$trim,info[7]==indexes[[tag]],
            info[8]==file_sha("../investigations/fragments/align.py"))
  matched <- grep(" verified immutable chunk ",lines,value=TRUE)
  if (!length(matched)) return(NULL)
  input <- do.call(rbind,strsplit(matched," ",fixed=TRUE))
  data.frame(file=basename(file),index=tag,run=name,chunk=input[,5],sha256=input[,6])
}
jobs <- do.call(rbind,lapply(logs,inspect_chunk))
i <- match(paste(jobs$index,jobs$run,jobs$chunk),paste(records$index,records$run,records$chunk))
if (anyNA(i) || any(jobs$sha256!=records$sha256[i])) {
  print(jobs[is.na(i) | jobs$sha256!=records$sha256[i], ])
  stop("Worker chunk missing from final mapping")
}
print(table(jobs$index,jobs$run))
write_precise(jobs,file.path(mask_tables,"worker_chunks.tsv"))

# 2. Use only the original paired subset. Before comparing new
# mappings both mates in every chunk must match the recorded digest.
# Sections 20c and 45ad2 describe the upstream trim and normal study.
matched <- library_table[library_table$index=="full" & library_table$assay!="H3K4me3_normal", ]
availability <- dplyr::bind_rows(lapply(matched$run,function(name) {
  manifest <- jsonlite::fromJSON(file.path(lab_records,paste0(name,"_trim.json")))
  directory <- file.path(trim_root,name)
  files <- file.path(directory,names(manifest$hashes))
  data.frame(run=name,route=manifest$route,required=length(files),found=sum(file.exists(files)),
       reports=sum(file.exists(file.path(directory,c("fastp.json","fastp.html")))))
}))
print(availability)
write_precise(availability,file.path(mask_tables,"mapping_inputs.tsv"))

# 3. If the verified mates become available, reuse that exact one
# set of files in both Bowtie calls. Provide a new destination and
# enough space for the retained BAMs before this optional rebuild.
if (nzchar(new)) {
  stopifnot(run %in% matched$run)
  directory <- file.path(trim_root,run)
  record <- jsonlite::fromJSON(file.path(lab_records,paste0(run,"_trim.json")))
  mm10 <- fread(file.path(work_root,"reference_data/mm10.fa.fai"),header=FALSE)
  for (index in names(indexes)) {
    totals <- align_same_mates(run,directory,file.path(new,run,index),record,indexes[[index]],mm10,mariner,threads)
    print(totals)
  }
} else cat("No fresh alignment. Recorded input availability under",mask_tables,"\n")
