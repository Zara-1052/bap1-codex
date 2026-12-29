# 27_esc/section_27d2_local_reads.R
# Can the numerical spot IDs recover the original mates independently?
# Unit: a normalized SRA spot and its corresponding ENA FASTQ pair.
# Inputs: 27a roster, 27d ranges and staged SRR*.sra and/or
# SRR*_1.fastq.gz and SRR*_2.fastq.gz files in BAP1_CONWAY_INPUT.
# Outputs: optional paired reads, QC and alignments in BAP1_CONWAY_RUN.
# The complete raw files are absent on EC2. This section makes no transfers.
# Working directory: research/R
# Rscript 27_esc/section_27d2_local_reads.R

library(data.table)
setDTthreads(1L)
source("27_esc/paired_alignments.R")
source("27_esc/assign_species.R")
run_id <- Sys.getenv("BAP1_CONWAY_SAMPLE","SRR13204623")
input <- Sys.getenv("BAP1_CONWAY_INPUT")
output <- Sys.getenv("BAP1_CONWAY_RUN")
index_name <- Sys.getenv("BAP1_CONWAY_INDEX","full")
toolkit <- "/home/ubuntu/miniconda3/envs/te_analysis/bin"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
base <- file.path(work,"retained/polycomb/conway")
align <- file.path(base,"tools/bowtie-align-s")
sample <- fread("27_esc/tables/sources/conway_libraries.tsv",integer64="double")[run_accession==run_id]
all_ranges <- rbind(fread("27_esc/tables/sampling/conway_ev_ranges.tsv"),
                    fread("27_esc/tables/sampling/unused_plan_ranges.tsv"))
blocks <- all_ranges[run==run_id]
stopifnot(nrow(sample)==1L,nrow(blocks)>0L,index_name %in% c("hard","full"))
print(sample[,.(run_accession,title,read_count,bytes,md5)])
preview <- c(1L,2L,501:503,20000:20002)
requested <- unlist(Map(seq.int,blocks$start,blocks$end),use.names=FALSE)
stopifnot(length(requested)==sum(blocks$n),all(diff(requested)>0L))
selection <- paste(blocks$start,blocks$end,sep="-",collapse=",")
cat("Selected",length(requested),"of",sample$read_count,"paired spots\n")

# 27d2.1  Compare mates by spot number and original sequence order ----
# vdb-dump returns paired records consecutively. Headers must agree
# before rewriting them as plain numeric identifiers with /1 and /2.
standardize <- function(d,ids,mate,source) {
  first <- sub(" .*","",d[1L,])
  if (source=="SRA") {
    expected <- paste0("@",run_id,".sra.",ids,".",mate)
  } else {
    first <- sub(paste0("/",mate,"$"),"",first)
    expected <- paste0("@",run_id,".",ids)
  }
  if (!identical(first,expected)) stop("First mate-name discrepancy ",first[which(first!=expected)[1L]])
  stopifnot(all(startsWith(d[3L,],"+")),all(nchar(d[2L,])==nchar(d[4L,])),all(nchar(d[2L,])>0L))
  d[1L,] <- paste0("@",ids,"/",mate)
  d[3L,] <- "+"
  d
}
extract_sra <- function(path,dest) {
  stopifnot(unname(tools::md5sum(path))==sample$md5,file.size(path)==sample$bytes)
  env <- c(paste0("HOME=",dest),paste0("TMPDIR=",dest),paste0("NCBI_SETTINGS=",file.path(dest,"settings.mkfg")))
  stopifnot(system2(file.path(toolkit,"vdb-validate"),shQuote(path),env=env)==0L)
  decode <- function(ids,format,extra=NULL,result) {
    args <- c(shQuote(path),"--disable-multithreading","--rows",ids,"--format",format,extra)
    stopifnot(system2(file.path(toolkit,"vdb-dump"),args,stdout=result,env=env)==0L)
  }
  prefix <- "1-2,501-503,20000-20002"
  inspect <- file.path(dest,"spot_probe.fq")
  decode(prefix,"tab",c("--columns","READ_LEN,READ_TYPE,READ_FILTER"),file.path(dest,"spot_probe.tsv"))
  decode(prefix,"fastq1",result=inspect)
  eight <- matrix(readLines(inspect),nrow=4L)
  stopifnot(ncol(eight)==2L*length(preview))
  for (mate in 1:2) standardize(eight[,seq.int(mate,ncol(eight),by=2L),drop=FALSE],preview,mate,"SRA")
  fastq <- file.path(dest,"interleaved.fq")
  decode(selection,"fastq1",result=fastq)
  con <- file(fastq,"r")
  on.exit(close(con))
  paths <- file.path(dest,paste0("selected",1:2,".fq"))
  handles <- lapply(paths,file,open="w")
  on.exit(lapply(handles,close),add=TRUE)
  nt <- 0
  lengths <- integer(52L)
  for (first in seq.int(1L,length(requested),by=25000L)) {
    ids <- requested[first:min(first+24999L,length(requested))]
    text <- readLines(con,n=8L*length(ids))
    stopifnot(length(text)==8L*length(ids))
    d <- matrix(text,nrow=4L)
    for (mate in 1:2) {
      pairs <- standardize(d[,seq.int(mate,ncol(d),by=2L),drop=FALSE],ids,mate,"SRA")
      sizes <- nchar(pairs[2L,])
      nt <- nt+sum(sizes)
      lengths <- lengths+tabulate(sizes,nbins=52L)
      writeLines(as.vector(pairs),handles[[mate]])
    }
  }
  stopifnot(length(readLines(con,n=1L))==0L,nt<=sample$base_count,nt<=400000000)
  fwrite(data.table(length=1:52,reads=lengths),file.path(dest,"read_lengths_52nt_and_under.tsv"),sep="\t")
  paths
}
extract_mirror <- function(path,dest,mate) {
  expected_bytes <- as.numeric(strsplit(sample$fastq_bytes,";",fixed=TRUE)[[1L]][mate])
  expected_md5 <- strsplit(sample$fastq_md5,";",fixed=TRUE)[[1L]][mate]
  stopifnot(file.size(path)==expected_bytes,unname(tools::md5sum(path))==expected_md5)
  input <- gzfile(path,"rt")
  out <- file.path(dest,paste0("mirror",mate,".fq"))
  output <- file(out,"w")
  on.exit({close(input); close(output)})
  n <- total <- 0L
  repeat {
    text <- readLines(input,n=100000L)
    if (!length(text)) break
    stopifnot(length(text)%%4L==0L)
    d <- matrix(text,nrow=4L)
    ids <- n+seq_len(ncol(d))
    selected <- ids>=min(requested) & ids<=max(requested)
    ix <- findInterval(ids,blocks$start)
    selected <- selected & ix>0L & ids<=blocks$end[pmax(ix,1L)]
    if (any(selected)) {
      pairs <- standardize(d[,selected,drop=FALSE],ids[selected],mate,"ENA")
      writeLines(as.vector(pairs),output)
    }
    n <- n+ncol(d)
    total <- total+sum(selected)
  }
  stopifnot(n==sample$read_count,total==length(requested))
  out
}

# 27d2.2  Trim the two mates as one library, then map to each species ----
# Never substitute the 5,000-pair input or IP probe for a full library.
if (nzchar(input) && nzchar(output)) {
  archive <- file.path(input,paste0(run_id,".sra"))
  mirror <- file.path(input,paste0(run_id,"_",1:2,".fastq.gz"))
  folder <- file.path(output,index_name,run_id)
  if (dir.exists(folder)) stop("Use an empty destination for ",run_id)
  dir.create(folder,recursive=TRUE)
  folder <- normalizePath(folder)
  selected <- if (file.exists(archive)) extract_sra(archive,folder)
  if (all(file.exists(mirror))) {
    paired <- vapply(1:2,function(m)extract_mirror(mirror[m],folder,m),"")
    if (!is.null(selected)) stopifnot(all(vapply(selected,sha_file,"")==vapply(paired,sha_file,"")))
    else selected <- paired
  }
  stopifnot(length(selected)==2L)
  trimmed <- file.path(folder,paste0("trim",1:2,".fq"))
  args <- c("-i",selected[1L],"-I",selected[2L],"-o",trimmed[1L],"-O",trimmed[2L],"--thread","1",
      "--detect_adapter_for_pe","--trim_poly_g","--length_required","20",
      "--json",file.path(folder,"fastp.json"),"--html",file.path(folder,"fastp.html"))
  stopifnot(system2("fastp",shQuote(args),stderr=file.path(folder,"fastp.log"))==0L)
  qc <- jsonlite::fromJSON(file.path(folder,"fastp.json"))$summary
  survived <- qc$after_filtering$total_reads/2L
  stopifnot(qc$before_filtering$total_reads==2L*length(requested),
            survived==floor(survived),survived>0L,survived<=length(requested))
  print(vapply(c(selected,trimmed),sha_file,""))
  references <- c(mouse=if(index_name=="hard") "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"
                  else file.path(work,"reference_data/mm10_full/mm10"),fly=file.path(base,"dm6"))
  profiles <- list()
  for (species in names(references)) {
    file <- file.path(folder,paste0(species,".sam"))
    log <- file.path(folder,paste0(species,".log"))
    flags <- c(mapper_flags,"-s",0L,"-u",survived,references[[species]],"-1",trimmed[1L],"-2",trimmed[2L])
    stopifnot(system2(align,shQuote(flags),stdout=file,stderr=log)==0L)
    records <- read_alignment(file,species)
    print(check_mapper_counts(log,records,survived))
    profiles[[species]] <- records[,..compact_fields]
  }
  assigned <- species_assignment(profiles$mouse,profiles$fly,blocks,survived)
  print(assigned$metrics)
  saveRDS(assigned,file.path(folder,"species.rds"))
  cat("Saved the local reconstruction in",folder,"\n")
} else cat("Full raw mates were removed. Use 27e for checks starting at retained mapper outputs.\n")
