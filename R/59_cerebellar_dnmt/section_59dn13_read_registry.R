# 59_cerebellar_dnmt/section_59dn13_read_registry.R
# What can we verify about the four paired sequencing runs without reassigning any sample?
# Unit: a sequencing mate, including exact source identity and byte count.
# Inputs: archived ENA metadata, successful log, GSE67292 SOFT, supplementary read totals.
# Outputs: 59_cerebellar_dnmt/raw/registry.tsv, sequencing_totals.tsv, logged_pairs.rds
# and reference_files.tsv. No data are fetched.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn13_read_registry.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/alignment_inputs.R")
dir.create(dnmt_raw,showWarnings=FALSE)
metadata <- read.delim(file.path(study_archive,"results/raw_metadata.tsv")) %>% arrange(run_accession)
log <- readLines(file.path(study_archive,"logs/raw_sources.log"))
geo <- geo_samples(file.path(gabel_directory,"GSE67292_family.soft.gz"))
inputs <- read.delim(file.path(gabel_tables,"gabel_inputs.tsv"))[1:4,]
paper <- file.path(gabel_directory,basename(inputs$paper[1]))
stopifnot(identical(names(geo),inputs$gsm),identical(metadata$experiment_accession,paste0("SRX",968945:968948)),
          all(metadata$library_layout=="PAIRED"),file_sha(paper)==inputs$hash_paper[1])
stopifnot(file_sha(file.path(gabel_directory,"GSE67292_family.soft.gz"))==inputs$hash_metadata[1])

# 1. Link the release by both experiment and BioSample. A published
# read total and the number of reported ENA pairs need not coincide.
workbook <- readxl::read_excel(paper,sheet="Dnmt3a cKO_Bisulfite-seq_Reads",range="B4:B7",
                             col_names=FALSE,.name_repair="minimal")
totals <- data.frame(gsm=inputs$gsm,run=metadata$run_accession,reported=workbook[[1]],
              pairs=metadata$read_count,bases=metadata$base_count)
totals$pair_minus_report <- totals$pairs-totals$reported
print(totals)
write_precise(totals,file.path(dnmt_raw,"sequencing_totals.tsv"))

# 2. Each archived metadata cell has two values in mate order.
# Use the retained MD5 and size for validation only when the actual
# file exists. Otherwise keep the SHA and observed preview missing.
registry <- logged <- list()
for (i in 1:4) {
  row <- metadata[i,]
  record <- geo[[i]]
  gsm <- names(geo)[i]
  run <- row$run_accession
  stopifnot(any(grepl(paste0("term=",row$experiment_accession),record,fixed=TRUE)),
            any(grepl(paste0("/",row$sample_accession),record,fixed=TRUE)))
  fields <- function(value) strsplit(value,";",fixed=TRUE)[[1]]
  links <- fields(row$fastq_ftp)
  sizes <- as.numeric(fields(row$fastq_bytes))
  digests <- fields(row$fastq_md5)
  stopifnot(length(links)==2L,length(sizes)==2L,length(digests)==2L)
  example <- list()
  for (mate in 1:2) {
    file <- basename(links[mate])
    url <- paste0("https://",links[mate])
    md5 <- digests[mate]
    size <- sizes[mate]
    stopifnot(startsWith(links[mate],"ftp.sra.ebi.ac.uk/vol1/fastq/"),
              file==paste0(run,"_",mate,".fastq.gz"))
    index <- which(log==paste(gsm,run,mate,md5))
    stopifnot(length(index)==1L)
    example[[mate]] <- parse_mate(log[index+1:4])
    source <- file.path(raw_directory,file)
    present <- file.exists(source)
    sha256 <- NA_character_
    if (present) {
      stopifnot(file.size(source)==size,unname(tools::md5sum(source))==md5)
      sha256 <- file_sha(source)
      con <- gzfile(source,"rt")
      observed <- parse_mate(readLines(con,n=4L))
      close(con)
      stopifnot(identical(observed,example[[mate]]))
    }
    registry[[length(registry)+1L]] <- data.frame(gsm,run,mate,url,file,md5,sha256,size,present)
  }
  logged[[run]] <- pair_reads(example[[1]],example[[2]],run)
}
mates <- bind_rows(registry)
examples <- bind_rows(logged)
stopifnot(all(examples$id==paste0("@",metadata$run_accession,".1")))
print(mates[c("gsm","run","mate","size","present")])
write_precise(mates,file.path(dnmt_raw,"registry.tsv"))
saveRDS(examples,file.path(dnmt_raw,"logged_pairs.rds"))

# 3. Verify the complete alignment reference and its existing index.
# The later autosomal check compares actual bases with the lab genome.
paths <- c(mm10_complete,paste0(mm10_complete,".fai"))
reference <- data.frame(file=basename(paths),bytes=file.size(paths),sha256=vapply(paths,file_sha,""))
stopifnot(nrow(read.delim(paths[2],header=FALSE))==66L)
write_precise(reference,file.path(dnmt_raw,"reference_files.tsv"))
cat(sum(mates$present),"full mates and",nrow(examples),"logged pairs in",dnmt_raw,"\n")
