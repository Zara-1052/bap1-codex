# 54_tissue/section_54f_control_reads.R
# Which read pairs support a cytosine call on lambda or pUC19?
# Unit: one spot with two 151-base reads. Keep both calls in overlapping ends.
# Inputs: 54e block manifest, methylation controls FASTA, candidate FASTQs
# and the first 1,024 unfiltered spot records from each block.
# Outputs: 54_tissue/calls/*.rds and tables/{control_screen,control_candidates}.tsv
# Working directory: research/R
# Rscript 54_tissue/section_54f_control_reads.R

source("54_tissue/control_placements.R")
source("shared/precision.R")
tables <- "54_tissue/tables"
output <- "54_tissue/calls"
dir.create(output,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/sequence/em_ranges")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
fasta <- file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
blocks <- read.delim(file.path(tables,"gu_blocks.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Only the plasmid is treated as circular. The index contains both
# orientations and excludes every repeated C/T-equivalent seed.
ref <- control_reference(fasta)
seeds <- control_index(ref)
print(cbind(ref[1:4],unique_seeds=tabulate(seeds$strand,4L)))

# 2. These FASTQs are sparse within the range. A missing spot outside
# the consecutive probe cannot be independently tested for a missed hit.
read_candidates <- function(folder,run) {
  records <- lapply(1:2,function(k) {
    lines <- readLines(file.path(folder,paste0("raw_",k,".fq")))
    stopifnot(length(lines)%%4==0L)
    mat <- matrix(lines,ncol=4L,byrow=TRUE)
    stopifnot(all(startsWith(mat[,1],paste0("@",run,"."))),
              all(nchar(mat[,2])==151L),all(mat[,3]=="+"),all(nchar(mat[,4])==151L))
    mat
  })
  stopifnot(identical(records[[1]][,1],records[[2]][,1]))
  data.frame(spot=as.integer(sub(".*[.]","",records[[1]][,1])),a=records[[1]][,2],
             qa=records[[1]][,4],b=records[[2]][,2],qb=records[[2]][,4])
}
read_probe <- function(folder,first) {
  x <- read.delim(file.path(folder,"raw.probe"),header=FALSE,quote="",comment.char="",
                  col.names=c("spot","bases","quality"))
  stopifnot(nrow(x)==1024L,all(x$spot==first+0:1023),all(nchar(x$bases)==302L),
            all(nchar(x$quality)==302L))
  data.frame(spot=x$spot,a=substr(x$bases,1,151),qa=substr(x$quality,1,151),
             b=substr(x$bases,152,302),qb=substr(x$quality,152,302))
}

# 3. Trace one block through the three 29-mer seeds, the 90–950 bp
# fragment test, the four-mismatch limit and the first observed bases.
first <- paste0(blocks$run[1],"_",blocks$block[1])
reads <- read_candidates(file.path(archive,first),blocks$run[1])
placements <- match_controls(reads,ref,seeds)
trial <- call_control_bases(reads,placements,ref)
print(head(trial$fragments))
print(head(trial$calls))
print(table(trial$fragments$compatible,trial$fragments$accepted))

# 4. Compare the opening screen to the candidate file before computing
# totals by control and strand. Store rejected placements with their spot.
analyze_block <- function(i) {
  b <- blocks[i, ]
  label <- paste0(b$run,"_",b$block)
  folder <- file.path(archive,label)
  reads <- read_candidates(folder,b$run)
  stopifnot(all(reads$spot>=b$start & reads$spot<=b$end),all(diff(reads$spot)>0))
  probe <- read_probe(folder,b$start)
  placed <- match_controls(probe,ref,seeds)
  found <- which(!is.na(placed$first) | !is.na(placed$second))
  j <- which(reads$spot<=max(probe$spot))
  if (!all(vapply(names(reads),function(k) identical(reads[[k]][j],probe[[k]][found]),TRUE)))
      stop(label," probe membership or sequence differs")
  locations <- match_controls(reads,ref,seeds)
  if (anyNA(locations$first+locations$second)) {
    empty <- which(is.na(locations$first) & is.na(locations$second))
    if (length(empty)) stop(label," lost both hits for spot ",reads$spot[empty[1]])
  }
  mapped <- call_control_bases(reads,locations,ref)
  hit <- mapped$fragments
  calls <- mapped$calls
  stopifnot(!anyDuplicated(calls[c("spot","mate","cycle")]),
            identical(unique(calls$spot),hit$spot[hit$accepted]),
            all(calls$cycle==ifelse(calls$mate==1,calls$offset,calls$length-1L-calls$offset)))
  qc <- data.frame(run=b$run,pairs=b$pairs,name=ref$name,reverse=ref$reverse,
          hit1=tabulate(hit$first,4),hit2=tabulate(hit$second,4),
          paired=tabulate(hit$first[hit$accepted],4),block=b$block,start=b$start,end=b$end)
  summary <- data.frame(run=b$run,block=b$block,probe=nrow(probe),probe_hits=length(found),
       saved_pairs=nrow(reads),compatible=sum(hit$compatible),paired=sum(hit$accepted),calls=nrow(calls))
  saveRDS(mapped,file.path(output,paste0(label,".rds")))
  cat(label,nrow(reads),"retained candidates,",sum(hit$accepted),"pairs,",nrow(calls),"calls\n")
  list(qc=qc,summary=summary)
}
results <- parallel::mclapply(seq_len(nrow(blocks)),analyze_block,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(bad[1]," ",results[[bad[1]]])
screen <- do.call(rbind,lapply(results,"[[","qc"))
support <- do.call(rbind,lapply(results,"[[","summary"))
print(colSums(support[3:8]))
write_precise(screen,file.path(tables,"control_screen.tsv"))
write_precise(support,file.path(tables,"control_candidates.tsv"))
cat("Saved candidate dispositions and control calls in",output,"\n")
