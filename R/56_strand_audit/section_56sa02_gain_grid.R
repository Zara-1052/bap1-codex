# 56_strand_audit/section_56sa02_gain_grid.R
# Which CpGs have a measurable strand gap in each mouse of a given pair?
# Unit: one eligible mm10 dyad in a clean 500 bp window with wide flanking clearance.
# Inputs: 56sa01 raw records, 45a and 45l tiles, 53e words, 04a mm10 reference checks.
# Outputs: panels/chr*.rds, tables/counts.tsv, excluded.tsv and historical/before_wide.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa02_gain_grid.R

source("56_strand_audit/audit_inputs.R")
dir.create("56_strand_audit/panels",showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
labels <- c("12","22","11","21")
called <- readRDS("45_acquisition/tables/windows.rds")
profile <- read_preferences()
source_sha <- read.delim("04_reference/tables/sequence.tsv")
letters <- do.call(rbind,lapply(profile$words,charToRaw))

# 1. Use the adult control pair in the *other* batch. For each pair
# define the adult level and both alternative P12 contrasts from raw
# tile labels. Retain the effect of forgetting the 4 kb clearance.
build_grid <- function(chr) {
  tiles <- read_500(chr)
  grid <- read_words(chr)
  stopifnot(all(rep(tiles$start,tiles$n)==500L*(grid$pos%/%500L)))
  before <- tiles$clean & tiles$n>=5
  use <- before & tiles$wide
  frame <- tiles[use,]
  i <- which(rep(use,tiles$n))
  pos <- grid$pos[i]
  code <- grid$codes[i]
  stopifnot(all(code>=0),all(grid$shifted[i]>=0),sum(frame$n)==length(pos))
  dna <- reference_bytes(chr)
  stopifnot(digest::digest(dna,algo="sha256",serialize=FALSE)==source_sha$sha_full[source_sha$chrom==chr])
  for (k in 1:8) stopifnot(all(dna[pos+k-3L]==letters[code+1L,k]))
  rm(dna)

  # 2. Read repeat length from the union of gain and loss windows.
  # The first attempt requested an absent field on the complete tile
  # table. Repeat status is used only inside an eligible gain subset.
  chosen <- called[called$chrom==chr,]
  stopifnot(!anyDuplicated(chosen$start))
  with_repeat <- frame$start %in% chosen$start[chosen$repeats_bp>0L]
  means <- function(first) (tiles[[paste0("total",first)]]+tiles[[paste0("total",first+2L)]])/2
  adult <- cbind(means(9L),means(8L))
  changes <- cbind(adult[,1]-means(0L),adult[,1]-means(1L),adult[,2]-means(0L),adult[,2]-means(1L))
  colnames(changes) <- labels
  omitted <- list()
  for (key in labels) for (arm in c("gain","loss")) {
    selection <- if (arm=="gain") changes[,key]>=20 else changes[,key]<= -20
    released <- sort(chosen$start[chosen[[paste0(arm,key)]]])
    stopifnot(identical(as.integer(released),as.integer(tiles$start[use & selection])))
    outside <- which(before & selection & !use)
    if (length(outside)) omitted[[paste(key,arm)]] <- data.frame(
        chrom=chr,start=tiles$start[outside],arm,split=key,change=changes[outside,key])
  }

  # 3. Interleave genomic keys for the two sides, match each
  # Bismark row at most once, and keep zero-depth pairs explicitly.
  axes <- as.vector(rbind(pos,pos+1L))
  stopifnot(all(diff(axes)>0L))
  counts <- array(0L,c(length(pos),4,2,2),dimnames=list(NULL,donors,c("plus","minus"),c("m","u")))
  audit <- excluded <- list()
  for (sample in donors) {
    raw <- readRDS(source_record(sample,chr))
    index <- match(raw$pos,axes)
    keep <- which(!is.na(index))
    stopifnot(!anyDuplicated(index[keep]))
    side <- 1L+(index[keep]-1L)%%2L
    dyad <- 1L+(index[keep]-1L)%/%2L
    stopifnot(all(raw$pos[keep]==pos[dyad]+side-1L))
    for (field in c("m","u")) {
      values <- matrix(0L,length(pos),2)
      values[cbind(dyad,side)] <- raw[[field]][keep]
      counts[,sample,,field] <- values
    }
    depth <- counts[,sample,,"m"]+counts[,sample,,"u"]
    audit[[sample]] <- data.frame(sample,chrom=chr,windows=nrow(frame),cg=length(pos),covered=length(keep),
         plus=sum(depth[,1]>0),minus=sum(depth[,2]>0),both=sum(rowSums(depth>0)==2),max_depth=max(depth))
    excluded[[sample]] <- data.frame(sample,chrom=chr,rows=nrow(raw),used=length(keep),
                          outside=sum(is.na(index)),first_outside=raw$pos[which(is.na(index))[1]])
  }
  stopifnot(max(counts)<65536L)
  saveRDS(list(pos=pos,code=code,off=grid$shifted[i],n=frame$n,repeat_flag=with_repeat,
               gc=frame$gc,adult=adult[use,],change=changes[use,],counts=counts),panel_file(chr))
  cat(chr,nrow(frame),"windows,",length(pos),"eligible sites\n")
  list(counts=dplyr::bind_rows(audit),excluded=dplyr::bind_rows(excluded),omitted=dplyr::bind_rows(omitted))
}
parts <- parallel::mclapply(autosomes,build_grid,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
counts <- dplyr::bind_rows(lapply(parts,"[[","counts"))
excluded <- dplyr::bind_rows(lapply(parts,"[[","excluded"))
before_wide <- dplyr::bind_rows(lapply(parts,"[[","omitted"))
print(aggregate(cbind(cg,covered,plus,minus,both)~sample,counts,sum))
print(subset(before_wide,chrom=="chr1" & arm=="gain" & split=="12"))
write_precise(counts,file.path(strand_tables,"counts.tsv"))
write_precise(excluded,file.path(strand_tables,"excluded.tsv"))
write_precise(before_wide,file.path(strand_history,"before_wide.tsv"))
cat("Saved the shared pilot panels and exclusions in",strand_tables,"\n")
