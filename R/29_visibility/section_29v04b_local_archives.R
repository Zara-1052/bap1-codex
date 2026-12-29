# 29_visibility/section_29v04b_local_archives.R
# How could an available normalized archive reproduce the paired comparison?
# Unit    a 2 × 101-bp spot in the 29v03 selection, including trimmed and unmapped pairs
# Inputs  a locally supplied SRR*.sra in BAP1_MASK_SRA, BAP1_PUBLIC_ACCESSION and a fresh BAP1_MASK_RUN
# Outputs optional selected and trimmed FASTQs, QC and the two-reference Parquet in BAP1_MASK_RUN
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v04b_local_archives.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("29_visibility/map_same_mates.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- "29_visibility/tables"
toolkit <- Sys.getenv("BAP1_SRA_BIN","/home/ubuntu/miniconda3/envs/te_analysis/bin")
bin <- file.path(work,"environments/mariner_env/bin")
run_id <- Sys.getenv("BAP1_PUBLIC_ACCESSION","SRR37101551")
local <- Sys.getenv("BAP1_MASK_SRA")
destination <- Sys.getenv("BAP1_MASK_RUN")
sample <- fread(file.path(folder,"mask_h3k27_libraries.tsv"),integer64="double")[run_accession==run_id]
spans <- fread(file.path(folder,"ranges.tsv"))[run==run_id]
contigs <- fread("04_reference/tables/index_sequences.tsv")[index=="lab"]
indices <- unique(fread(file.path(folder,"mask_h3k27_indices.tsv"))[,.(reference,index_path)])
threads <- 2L
portion <- 600000L

# 29v04b.1  Select the complete pairs by original one-based spot number ----
# The probe from 29v04 cannot stand in for a complete input.
# Supply a normalized archive with the matching size and MD5.
stopifnot(nrow(sample)==1L)
requested <- unlist(Map(seq.int,spans$start,spans$end),use.names=FALSE)
stopifnot(length(requested)==2000000L,all(diff(requested)>0))
print(sample[,.(run_accession,label,read_count,md5,size)])
selection <- paste(spans$start,spans$end,sep="-",collapse=",")
extract_pairs <- function(path,dir) {
  destination <- file.path(dir,paste0("untrimmed",1:2,".fq"))
  handles <- lapply(destination,file,open="w")
  on.exit(lapply(handles,close))
  settings <- c(paste0("HOME=",dir),paste0("TMPDIR=",dir),
                paste0("NCBI_SETTINGS=",file.path(dir,"user-settings.mkfg")))
  stopifnot(system2(file.path(toolkit,"vdb-validate"),shQuote(path),env=settings)==0L)
  args <- c(file.path(toolkit,"vdb-dump"),path,"--disable-multithreading","--rows",selection,"--format","fastq1")
  stream <- pipe(paste(c("env",shQuote(settings),shQuote(args)),collapse=" "),"r")
  on.exit(close(stream),add=TRUE)
  for (first in seq.int(1L,length(requested),by=25000L)) {
    ids <- requested[first:min(length(requested),first+24999L)]
    text <- readLines(stream,n=8L*length(ids))
    stopifnot(length(text)==8L*length(ids))
    lines <- matrix(text,nrow=4L)
    for (j in 1:2) {
      mate <- lines[,seq.int(j,ncol(lines),by=2L),drop=FALSE]
      expected <- paste0("@",basename(path),".",ids,".",j)
      stopifnot(identical(expected,sub(" .*","",mate[1L,])),all(startsWith(mate[3L,],"+")),
          all(nchar(mate[2L,])==101L),all(nchar(mate[4L,])==101L))
      mate[1L,] <- paste0("@",ids,"/",j)
      mate[3L,] <- "+"
      writeLines(as.vector(mate),handles[[j]])
    }
  }
  stopifnot(!length(readLines(stream,n=1L)))
  destination
}

# 29v04b.2  Trim paired files once and align the same surviving spots twice ----
# Each alignment block starts at a zero-based offset after filtering.
# Keep every state and join the two alignments by numerical spot ID.
if (!nzchar(local) || !nzchar(destination)) {
  cat("No archive staged. See the actual complete mapping receipts in 29v05.\n")
} else {
  source_path <- file.path(local,paste0(run_id,".sra"))
  stopifnot(file.exists(source_path),file.size(source_path)==sample$size,
           unname(tools::md5sum(source_path))==sample$md5)
  dir <- file.path(destination,run_id)
  if (dir.exists(dir)) stop("Choose a fresh destination for ",run_id)
  dir.create(dir,recursive=TRUE)
  dir <- normalizePath(dir)
  raw <- extract_pairs(normalizePath(source_path),dir)
  trimmed <- file.path(dir,paste0("trimmed",1:2,".fq"))
  report <- file.path(dir,"fastp.json")
  options <- c("-i",raw[1],"-I",raw[2],"-o",trimmed[1],"-O",trimmed[2],
         "--thread",1L,"--length_required",20L,"--detect_adapter_for_pe","--trim_poly_g",
         "--json",report,"--html",file.path(dir,"fastp.html"))
  stopifnot(system2(file.path(bin,"fastp"),shQuote(options))==0L)
  qc <- jsonlite::fromJSON(report)$summary
  kept <- qc$after_filtering$total_reads/2
  stopifnot(qc$before_filtering$total_reads==2*length(requested),
       qc$before_filtering$total_bases==202*length(requested),kept%%1==0L,
       kept>0L,kept<=length(requested))
  files <- c(raw,trimmed)
  fwrite(data.table(mate=basename(files),sha256=vapply(files,mask_hash,"")),
      file.path(dir,"receipts.tsv"),sep="\t")
  data <- list()
  for (ref in mask_labels) {
    index <- indices[reference==ref,index_path]
    starts <- seq.int(0L,kept-1L,by=threads*portion)
    blocks <- lapply(starts,function(i)
        align_spots(file.path(bin,"bowtie2"),trimmed,index,contigs,i,min(kept-i,threads*portion),threads))
    data[[ref]] <- rbindlist(blocks)
    print(c(mapping_counts(data[[ref]]),tlen_disagree=sum(data[[ref]]$tlen_disagree)))
  }
  paired <- join_mappings(data$hard,data$full,spans)
  pa <- reticulate::import("pyarrow",convert=FALSE)
  pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
  widths <- c(4L,1L,rep(c(4L,4L,2L,2L,1L,1L,1L,1L),2))
  types <- list(pa$uint8(),pa$uint16(),NULL,pa$uint32())
  arrays <- Map(function(v,w)pa$array(v,type=types[[w]]),paired,widths)
  table <- pa$Table$from_arrays(unname(arrays),names=as.list(names(paired)))
  path <- file.path(dir,paste0(run_id,".parquet"))
  pq$write_table(table,path,compression="zstd",use_dictionary=as.list(names(paired)[widths!=4L]))
  cat("Saved",nrow(paired),"paired records in",path,"\n")
}
