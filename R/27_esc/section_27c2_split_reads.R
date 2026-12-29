# 27_esc/section_27c2_split_reads.R
# Does parallel or staggered parsing move a paired spot?
# Unit: each 5,000-pair input prefix under a split alignment.
# Inputs: 27c pilot mates and one-thread SAMs, original Bowtie 1.2.3
# and 27b indexes. Linux taskset limits the child to one processor.
# Outputs: tables/probe/parallel_counts.tsv and compact field digests.
# Working directory: research/R
# Rscript 27_esc/section_27c2_split_reads.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/paired_alignments.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/polycomb/conway")
base <- "27_esc/tables/probe"
pilot <- file.path(base,"pilot")
out <- file.path(base,"parallel")
dir.create(out,showWarnings=FALSE)
mapper <- file.path(archive,"tools/bowtie-align-s")
affinity <- Sys.getenv("BAP1_CONWAY_CPU","28")
mates <- normalizePath(file.path(pilot,paste0("mate",1:2,".fq")))
index <- c(hard="/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10",
           full=file.path(work,"reference_data/mm10_full/mm10"),fly=file.path(archive,"dm6"))
settings <- rbind(CJ(reference="hard",threads=3:4,species=c("mouse","fly")),
                  CJ(reference="full",threads=2:8,species=c("mouse","fly")))
settings[,cut:=fifelse(reference=="hard",1973L,2147L)]
# 27c2.1  Recombine records by numeric spot, never by output order ----
# A split starts after an odd number of pairs. The reader must split
# between pairs, never between mates. Each job receives both FASTQs.
align_part <- function(set,start,n) {
  label <- paste(set$reference,set$threads,set$species,start,sep="_")
  sam <- file.path(out,paste0(label,".sam"))
  log <- file.path(out,paste0(label,".log"))
  ref <- index[[if (set$species=="fly") "fly" else set$reference]]
  flags <- mapper_flags
  flags[match("-p",flags)+1L] <- set$threads
  args <- c("-c",affinity,mapper,flags,"-s",start,"-u",n,ref,"-1",mates[1L],"-2",mates[2L])
  cat(format(Sys.time()),"taskset",paste(args,collapse=" "),"\n")
  status <- system2("taskset",args,stdout=sam,stderr=log)
  if (status!=0L) stop(paste(tail(readLines(log)),collapse="\n"))
  d <- read_alignment(sam,set$species)
  print(check_mapper_counts(log,d,n))
  d[,..compact_fields]
}
results <- list()
for (i in seq_len(nrow(settings))) {
  setting <- settings[i]
  key <- if (setting$species=="fly") "fly" else setting$reference
  sam <- file.path(pilot,paste0(key,"_Bowtie1_whole.sam"))
  original <- read_alignment(sam,setting$species)[order(spot),..compact_fields]
  a <- align_part(setting,0L,setting$cut)
  b <- align_part(setting,setting$cut,5000L-setting$cut)
  combined <- rbind(a,b)[order(spot)]
  if (!identical(original,combined)) {
    print(head(combined[!original,on=compact_fields]))
    stop("Split result differs from the unsplit mapping")
  }
  receipt <- digest::digest(compact_bytes(combined),algo="sha256",serialize=FALSE)
  results[[i]] <- cbind(setting,spots=5000L,reported=nrow(combined),
      unique=sum(combined$ch>0L),suppressed=sum(combined$ch==0L),
      labels_sha=receipt,sam_sha=sha_file(sam),mate_1_sha=sha_file(mates[1L]),mate_2_sha=sha_file(mates[2L]))
}
all <- rbindlist(results)
print(all[,.(reference,species,threads,reported,unique,suppressed)])
write_precise(all,file.path(base,"parallel_counts.tsv"))
cat("Saved",nrow(all),"split mapping checks in",base,"\n")
