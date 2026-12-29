# 29_normal_reference/section_29no24_local_reads.R
# How would the retained external fragments be generated from the original normalized archives?
# Unit    one SRA spot with two 101-base mates, then a selected contiguous alignment batch
# Inputs  29no20–21 registration, local SRA files if separately staged, vdb-dump, fastp and Bowtie2
# Outputs archive availability, optional separate run folders, trimmed mates and compact pair records
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no24_local_reads.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_normal_reference/tables/alignment"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- fread("29_coding/tables/parmar_libraries.tsv",integer64="double")
study <- "../investigations/polycomb"
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/parmar")
source("29_normal_reference/local_archive.R")
source("29_normal_reference/prefix_barcodes.R")
root <- Sys.getenv("BAP1_PARMAR_SRA")
destination <- Sys.getenv("BAP1_PARMAR_OUTPUT")
selected <- Sys.getenv("BAP1_PARMAR_ACCESSION",samples$accession[1])
part <- as.integer(Sys.getenv("BAP1_PARMAR_PART","1"))
threads <- as.integer(Sys.getenv("BAP1_PARMAR_THREADS","1"))
index <- Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
mariner <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/mariner_env")
toolkit <- Sys.getenv("TE_ANALYSIS","/home/ubuntu/miniconda3/envs/te_analysis")
bin <- file.path(mariner,"bin")
intervals <- fread(file.path(out,"trimming.tsv"))

# 29no24.1  Check local availability without contacting a remote service ----
paths <- file.path(root,paste0(samples$accession,".sra"))
available <- samples[,.(accession,reads,size,md5)]
available[,staged:=nzchar(root) & file.exists(paths)]
print(available)
write_precise(available,file.path(out,"archive_availability.tsv"))
sample <- samples[accession==selected]
portion <- intervals[run==selected & partition==part]
stopifnot(nrow(sample)==1L,nrow(portion)==1L,threads %in% 1:4)
print(portion[,.(run,start,end,spots,pairs)])
stage <- paths[match(selected,samples$accession)]

# 29no24.2  Extract one complete historical interval ----
# The same command can process any one of the 39 raw intervals.
# Preserve the selected reads, trim counts and mapping records.
if (!available[accession==selected,staged] || !nzchar(destination)) {
  cat("No local archive and output pair provided. Only registration checked. Use 29no22 for existing fragments.\n")
} else {
  stopifnot(file.size(stage)==sample$size,unname(tools::md5sum(stage))==sample$md5)
  folder <- file.path(destination,selected,paste0("part_",part))
  if (dir.exists(folder)) stop("Use a new partition folder at ",folder)
  dir.create(folder,recursive=TRUE)
  folder <- normalizePath(folder)
  settings <- c(paste0("HOME=",shQuote(folder)),paste0("NCBI_SETTINGS=",shQuote(file.path(folder,"user-settings.mkfg"))))
  check <- system2(file.path(toolkit,"bin/vdb-validate"),shQuote(normalizePath(stage)),env=settings)
  stopifnot(check==0L)
  reads <- decode_staged_pairs(stage,portion$start,portion$end,folder,length_bp=101L)
  stopifnot(reads$pairs==portion$spots,reads$bases==202*reads$pairs)
  if (part==1L) {
    templates <- standard_barcodes(Sys.getenv("KMETSTAT_TEMPLATE","/media/rs_256/k_metstat_script.sh"))
    counts <- rbindlist(lapply(1:2,function(k)
           cbind(mate=k,templates,hits=barcode_prefix(reads$paths[k],templates))))
    write_precise(counts,file.path(folder,"prefix_hits.tsv"))
    if (selected==samples$accession[1L]) {
      slices <- file.path(folder,c("first","second"))
      for (s in slices) dir.create(s)
      a <- decode_staged_pairs(stage,2999997L,3000002L,slices[1],length_bp=101L)
      b <- decode_staged_pairs(stage,3000001L,3000005L,slices[2],length_bp=101L)
      for (k in 1:2) stopifnot(identical(tail(readLines(a$paths[k]),8L),head(readLines(b$paths[k]),8L)))
    }
  }

  # 29no24.3  Trim without removing one mate from a surviving pair ----
  mates <- file.path(folder,paste0("trim",1:2,".fastq.gz"))
  report <- file.path(folder,"fastp.json")
  trim_args <- c("-i",reads$paths[1L],"-I",reads$paths[2L],"-o",mates[1L],"-O",mates[2L],
       "--thread",1L,"--length_required",20L,"--detect_adapter_for_pe","--trim_poly_g",
       "--compression",1L,"--json",report,"--html",file.path(folder,"fastp.html"))
  stopifnot(system2(file.path(bin,"fastp"),shQuote(trim_args))==0L)
  trim <- jsonlite::fromJSON(report)$summary
  n <- trim$after_filtering$total_reads/2
  stopifnot(n>0L,n==floor(n),trim$before_filtering$total_reads==2*reads$pairs,n<=reads$pairs)

  # 29no24.4  Check the pilot split and retain the bounded alignments ----
  decoder <- compile_bam_reader(mariner)
  run_range <- function(start,count)
    map_fragment_range(mates,start,count,index,threads,bin,decoder)
  if (selected==samples$accession[1L] && part==1L) {
    first <- run_range(0L,2000L)
    second <- run_range(2000L,3000L)
    combined <- run_range(0L,5000L)
    stopifnot(identical(as.data.frame(rbind(first$fragments,second$fragments)),as.data.frame(combined$fragments)),
          all(first$totals+second$totals==combined$totals))
  }
  capacity <- 750000L*threads
  start <- seq.int(0L,n-1L,by=capacity)
  aligned <- lapply(start,function(i) run_range(i,min(n-i,capacity)))
  summary <- colSums(do.call(rbind,lapply(aligned,"[[","totals")))
  stopifnot(summary[["all_pairs"]]==n)
  pairs <- rbindlist(lapply(aligned,"[[","fragments"))
  saveRDS(pairs,file.path(folder,"pairs.rds"))
  write_precise(as.data.table(as.list(summary)),file.path(folder,"alignment.tsv"))
  print(summary)
  # Pack the complete library only after all retained slices exist.
  numbers <- intervals[run==selected,partition]
  products <- file.path(destination,selected,paste0("part_",numbers),"pairs.rds")
  if (all(file.exists(products))) {
    assembled <- rbindlist(lapply(products,readRDS))
    setorder(assembled,ch,left,span,mapq,fwd_r1)
    write_adult_pairs(assembled,file.path(destination,selected,paste0(selected,".parquet")))
  }
}
