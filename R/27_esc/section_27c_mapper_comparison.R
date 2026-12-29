# 27_esc/section_27c_mapper_comparison.R
# Do two mappers accept the same spots on masked and full references?
# Unit: a paired spot among 5,000 retained WT input or H3K36me2 examples.
# Inputs: public FASTQ prefixes from the 27a EV roster, mapper and reference
# files checked in 27b. The IP prefix is trimmed, the input prefix is raw.
# Outputs: tables/probe paired records, mapping checks and edit distances.
# Working directory: research/R
# Rscript 27_esc/section_27c_mapper_comparison.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/paired_alignments.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/polycomb/conway")
prefixes <- file.path(work,"scratch/polycomb/conway")
out <- "27_esc/tables/probe"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
mapper <- file.path(archive,"tools/bowtie-align-s")
other <- Sys.which("bowtie2")
indexes <- c(hard="/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10",
             full=file.path(work,"reference_data/mm10_full/mm10"),fly=file.path(archive,"dm6"))
roster <- fread("27_esc/tables/sources/empty_vector.tsv")
samples <- roster[step<2L,.(run=run_accession,gsm,mark)]
samples[,folder:=c("pilot","pilot_second")]
sample_size <- 5000L

# 27c.1  Inspect complete input pairs before considering the alignment ----
# Retain the small prefixes with this analysis. The full two-million
# pair files were removed, so the prefix cannot check the rest of the run.
for (folder in samples$folder) {
  original <- file.path(prefixes,folder,paste0("mate",1:2,".fq"))
  local <- file.path(out,folder)
  dir.create(local,showWarnings=FALSE)
  copies <- file.path(local,basename(original))
  if (!all(file.exists(copies))) file.copy(original,local)
  ids <- lapply(1:2,function(mate) {
    rows <- matrix(readLines(copies[mate]),nrow=4L)
    stopifnot(ncol(rows)==sample_size,all(rows[3L,]=="+"),
      all(nchar(rows[2L,])==nchar(rows[4L,])),all(endsWith(rows[1L,],paste0("/",mate))))
    as.integer(sub("^@([0-9]+)/[12]$","\\1",rows[1L,]))
  })
  stopifnot(!anyNA(ids[[1L]]),identical(ids[[1L]],ids[[2L]]),all(diff(ids[[1L]])>0))
  cat(folder,"first and last IDs",range(ids[[1L]]),"\n")
}

# 27c.2  Run one mapper at a time ----
# Use one thread for deterministic splitting. In the full-index probe
# the earlier SAM headers recorded the original absolute FASTQ paths.
# Use those identical public files when available. Otherwise the records
# reproduce from the copies with the local path in the program header.
map_subset <- function(folder,index,version="Bowtie1",start=0L,n=sample_size,chunk=FALSE) {
  local <- normalizePath(file.path(out,folder))
  previous <- setwd(local)
  on.exit(setwd(previous))
  reads <- paste0("mate",1:2,".fq")
  original <- file.path(prefixes,folder,reads)
  if (index=="full" && all(file.exists(original))) {
    stopifnot(all(vapply(original,sha_file,"")==vapply(reads,sha_file,"")))
    reads <- original
  }
  label <- paste(index,version,if (chunk) paste0("part",start) else "whole",sep="_")
  sam <- paste0(label,".sam")
  log <- paste0(label,".log")
  ref <- indexes[[index]]
  source <- if (index=="fly") "fly" else "mouse"
  if (version=="Bowtie1") {
    program <- mapper
    options <- c(mapper_flags,if (chunk || index=="full") c("-s",start,"-u",n),ref)
  } else {
    program <- other
    options <- c(alternative_flags,"-x",ref)
  }
  args <- c(options,"-1",reads[1L],"-2",reads[2L])
  cat(folder,label,program,paste(args,collapse=" "),"\n")
  code <- system2(program,args,stdout=sam,stderr=log)
  if (code!=0L) stop(paste(tail(readLines(log)),collapse="\n"))
  d <- read_alignment(sam,source,version=="Bowtie1")
  if (version=="Bowtie1") print(check_mapper_counts(log,d,n))
  else stopifnot(nrow(d)==n)
  list(rows=d,hash=sha_file(sam))
}
first <- map_subset("pilot","hard","Bowtie1")
print(first$rows[1:4])
print(first$rows[,.(n=.N),by=.(proper,unmapped)])

# 27c.3  Compare before and after the two-mate MAPQ threshold ----
# Bowtie 1 retains only uniquely aligned proper pairs. Bowtie 2 uses a
# minimum mate quality of 30. A shared spot may still map elsewhere.
match_spots <- function(a,b) {
  shared <- merge(a[,.(spot,locus)],b[,.(spot,locus)],by="spot")
  stopifnot(!anyDuplicated(shared$spot))
  shared[,same:=locus.x==locus.y]
  shared
}
records <- receipt <- differences <- direct <- edit_counts <- list()
for (i in seq_len(nrow(samples))) {
  sample <- samples[i]
  folder <- sample$folder
  runs <- list()
  for (index in names(indexes)) {
    organism <- if (index=="fly") "fly" else "mouse"
    v1 <- if (i==1L && index=="hard") first else map_subset(folder,index)
    v2 <- map_subset(folder,index,"Bowtie2")
    a <- v1$rows
    b <- v2$rows
    stopifnot(all(a$spot %in% b$spot))
    x <- a[proper==TRUE]
    y <- b[proper==TRUE]
    high <- y[mq>=30L]
    shared <- match_spots(x,high)
    alone <- high[!x,on="spot"]
    id <- paste(sample$run,index)
    records[[id]] <- list(Bowtie1=a,Bowtie2=b)
    runs[[paste0(index,"_Bowtie1")]] <- x
    runs[[paste0(index,"_Bowtie2")]] <- high
    if (index=="full") {
      full_hash1 <- v1$hash
      full_hash2 <- v2$hash
    } else {
      receipt[[id]] <- data.table(run=sample$run,species=organism,total=nrow(b),
        v1=nrow(x),v2=nrow(y),v2_HQ=nrow(high),shared_HQ=nrow(shared),same_alignment_HQ=sum(shared$same),
        v2_HQ_only=nrow(alone),v2_HQ_only_nosub=sum(alone$nm==0L),v2_HQ_only_suppressed=sum(alone$spot %in% a$spot),
        v1_only=sum(!x$spot %in% y$spot),v1_has_not_HQ=sum(!x$spot %in% high$spot),
        v2_neither=sum(b$unmapped==2L),v2_one=sum(b$unmapped==1L),v2_discordant=sum(!b$proper & b$unmapped==0L),
        v1_sam_sha=v1$hash,v2_sam_sha=v2$hash)
      edit_counts[[id]] <- cbind(run=sample$run,species=organism,
                   high[,.(pairs=.N,only_v2=sum(spot %in% alone$spot)),by=nm])
    }
    # Check that reading the same fragments in two jobs did not change
    # placement. The hard-reference probe used 2,000 + 3,000 records.
    if (index=="full" || i==1L) {
      boundary <- if(index=="full") 1867L else 2000L
      part1 <- map_subset(folder,index,start=0L,n=boundary,chunk=TRUE)
      part2 <- map_subset(folder,index,start=boundary,n=sample_size-boundary,chunk=TRUE)
      pieces <- rbind(part1$rows,part2$rows)[order(spot)]
      stopifnot(identical(pieces[,..compact_fields],a[order(spot),..compact_fields]))
      hash <- digest::digest(compact_bytes(pieces),algo="sha256",serialize=FALSE)
      direct[[id]] <- data.table(run=sample$run,reference=index,species=organism,total_pairs=sample_size,
         reported=nrow(a),mapped=nrow(x),suppressed=nrow(a)-nrow(x),unmapped=sample_size-nrow(a),
         matched=nrow(pieces),sha=hash)
    }
  }
  tests <- list(c("hard_Bowtie1","full_Bowtie1"),c("hard_Bowtie2","full_Bowtie2"),
                c("full_Bowtie1","full_Bowtie2"))
  for (contrast in tests) {
    x <- runs[[contrast[1L]]]
    y <- runs[[contrast[2L]]]
    shared <- match_spots(x,y)
    differences[[paste(sample$run,contrast[1L],contrast[2L])]] <- data.table(run=sample$run,
       first=contrast[1L],second=contrast[2L],n=sample_size,accepted_first=nrow(x),accepted_second=nrow(y),
       only_first=nrow(x)-nrow(shared),only_second=nrow(y)-nrow(shared),both=nrow(shared),
       same=sum(shared$same),distinct=sum(!shared$same),
       first_mate=sha_file(file.path(out,folder,"mate1.fq")),second_mate=sha_file(file.path(out,folder,"mate2.fq")),
       full_v1_sha=full_hash1,full_v2_sha=full_hash2)
  }
}
print(rbindlist(receipt)[,.(run,species,v1,v2_HQ,shared_HQ,same_alignment_HQ)])
saveRDS(records,file.path(out,"paired_records.rds"))
write_precise(rbindlist(receipt),file.path(out,"conway_probe_alignments.tsv"))
write_precise(rbindlist(differences),file.path(out,"conway_full_probe.tsv"))
write_precise(rbindlist(direct),file.path(out,"split_vs_complete.tsv"))
write_precise(rbindlist(edit_counts),file.path(out,"edit_counts.tsv"))
cat("Saved two independent mapper checks in",out,"\n")
