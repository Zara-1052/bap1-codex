# 65_histones/04_overlap/section_65u_control_identity.R
# Could the developmental and mutant comparisons share control libraries?
# Unit    One distinct fragment with chromosome, left, span and read-1 strand.
# Inputs  Three H2AK119ub sheets, twelve indexed control BAMs, adult
#         alignments and remap metadata from 20a, 59d, 59g and 65n.
# Outputs 65_histones/04_overlap/tables/controls/{libraries,identity,
#         candidate_libraries}.tsv and one RDS per sequenced library.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65u_control_identity.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicRanges)})
source("shared/precision.R")
source("shared/formats.R")
out <- "65_histones/04_overlap/tables/controls"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sheets <- "/data2/rs_256/workdir/DPA/samplesheets"
inputs <- c(Dev="H2AK119ub_ctrl_dev.csv",GenoEarly="P12_K119ubsamples_instance.csv",
            GenoLate="K119ubsamples_instance.csv")
public <- read.delim("20_fragments/tables/public_metadata.tsv")
remapped <- read.delim("59_masking/tables/library_inputs.tsv")
tracks <- read.delim("59_masking/tables/read_identity.tsv")
counts <- read.delim("65_histones/03_adult/tables/readcount_map.tsv")
numbers <- c(1L,5L,12L,19L)
left <- 10000000L
right <- 15000000L
pad <- 5000L
data.table::setDTthreads(1L)
arrow <- reticulate::import("pyarrow",convert=FALSE)
arrow$set_cpu_count(1L)
arrow$set_io_thread_count(1L)
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)

# 1. Isolate the controls. The late genotype BAM paths are absent.
# The original review matched by date and took unused public controls
# in name order. Compare this with the independent 65n log assignments.
controls <- do.call(rbind,lapply(names(inputs),function(name) {
  d <- read.csv(file.path(sheets,inputs[[name]]),fileEncoding="UTF-8-BOM")
  d <- subset(d,Condition!="mut")
  data.frame(sample_sheet=d$SampleID,group=if (name=="Dev") paste0("Dev_",d$Condition) else name,
             recorded_path=d$bamReads,available=file.exists(d$bamReads))
}))
stopifnot(nrow(controls)==18L,!anyDuplicated(controls$sample_sheet))
adult <- which(controls$group=="GenoLate")
candidates <- subset(public,startsWith(public_name,"H2AK119ubLateCtrl"))
controls$source <- controls$recorded_path
controls$public_run <- NA_character_
controls$evidence <- "BAM"
matching <- list()
for (i in adult) {
  date <- as.character(as.Date(substr(basename(controls$recorded_path[i]),1L,6L),"%y%m%d"))
  possible <- candidates[candidates$collection_date==date,]
  possible <- possible[order(possible$public_name),]
  possible$available_now <- !possible$run_accession %in% controls$public_run
  pick <- which(possible$available_now)[1L]
  if (is.na(pick)) stop("No remaining public control on ",date)
  name <- controls$sample_sheet[i]
  run <- possible$run_accession[pick]
  identity <- subset(tracks,sample==run & method=="q30" & best)
  matched <- counts$count_assigned_run[counts$mark=="H2AK119ub" & counts$sid==name]
  chosen <- remapped[remapped$run==run & remapped$index=="lab",]
  stopifnot(nrow(identity)==1L,identity$expected,nrow(chosen)==1L,length(matched)==1L,matched==run)
  controls$source[i] <- chosen$path
  controls$public_run[i] <- run
  controls$evidence[i] <- "public, same date group"
  matching[[name]] <- data.frame(name,date,possible[c("run_accession","public_name","available_now")],
       chosen=possible$run_accession==run,log_match=possible$run_accession==matched,
       chosen_track=identity$track,chosen_correlation=identity$correlation)
}
write_precise(do.call(rbind,matching),file.path(out,"candidate_libraries.tsv"))
print(controls[c("sample_sheet","group","available","public_run")])

# 2. Integer-valued doubles encode chromosome and left base in the
# high part of the key and span with orientation in the low 17 bits.
# All keys here are below 2^53. Division by two removes orientation.
encode <- function(ch,start,span,forward) {
  stopifnot(all(ch %in% numbers),all(start>=left),all(start<right),
            all(span>0L & span<=65535L),!anyNA(forward))
  value <- (ch*1e9+start)*131072+span*2+as.integer(forward)
  stopifnot(all(value<2^53))
  sort(unique(value),method="radix")
}
# The BAM rule applies MAPQ to read one. The Parquet stores the
# minimum of both mates. Preserve these distinct input restrictions.
from_bam <- function(path) {
  chromosomes <- paste0("chr",numbers)
  get <- function(extra,headers) {
    query <- GRanges(chromosomes,IRanges(rep(left+1L-extra,4L),rep(right+extra,4L)))
    fields <- c("flag","pos","mpos","isize","mapq",if (headers) "qname")
    reads <- scanBam(path,param=ScanBamParam(which=query,what=fields))
    keys <- paste0(chromosomes,":",left+1L-extra,"-",right+extra)
    stopifnot(setequal(names(reads),keys))
    parts <- lapply(seq_along(keys),function(i) {
      x <- reads[[keys[i]]]
      bit <- function(mask) bitwAnd(x$flag,mask)!=0L
      use <- bit(64L) & bit(2L) & !bit(256L) & !bit(2048L) & x$mapq>=30L
      if (headers) use <- use & !bit(4L)
      d <- data.frame(ch=numbers[i],start=pmin(x$pos[use],x$mpos[use])-1L,
             span=abs(x$isize[use]),forward=!bit(16L)[use])
      if (headers) d$header <- x$qname[use]
      d
    })
    do.call(rbind,parts)
  }
  d <- get(0L,TRUE)
  d <- d[d$start>=left & d$start<right & d$span>0L & d$span<=65535L,]
  header <- ifelse(grepl(":",d$header),sub("^([^:]+:[^:]+:[^:]+).*","\\1",d$header),
                   sub("[.].*","",d$header))
  list(keys=encode(d$ch,d$start,d$span,d$forward),batch=paste(sort(unique(header)),collapse=","),
       raw=get(pad,FALSE))
}

# Read the retained columns by row group. Keep the wider range of
# endpoints separately for the quantitative coverage check in 65u2.
from_public <- function(path,checksum) {
  if (digest::digest(path,file=TRUE,algo="sha256")!=checksum) stop("Hash mismatch ",path)
  file <- pq$ParquetFile(path)
  on.exit(file$close())
  parts <- lapply(seq_len(as.integer(reticulate::py_to_r(file$num_row_groups)))-1L,function(i) {
    x <- file$read_row_group(i,columns=as.list(c("ch","left","span","mapq","fwd_r1")),use_threads=FALSE)
    d <- reticulate::py_to_r(x$to_pandas(use_threads=FALSE))
    use <- d$ch %in% numbers & d$left>=left-pad & d$left<right+pad & d$mapq>=30L
    data.frame(ch=d$ch[use],start=d$left[use],span=d$span[use],forward=d$fwd_r1[use])
  })
  raw <- do.call(rbind,parts)
  select <- raw[raw$start>=left & raw$start<right,]
  list(keys=encode(select$ch,select$start,select$span,select$forward),batch=NA_character_,raw=raw)
}

# 3. Compare every pair in both orientations of read one. One query
# matching several entries cannot occur because keys are unique.
compare <- function(a,b) {
  common <- length(intersect(a,b))
  first <- unique(floor(a/2))
  second <- unique(floor(b/2))
  shared <- length(intersect(first,second))
  data.frame(n_dev=length(a),n_geno=length(b),exact=common,
    overlap_smaller=common/min(length(a),length(b)),ignoring_orientation=shared,
    fraction_unoriented=shared/min(length(first),length(second)))
}
controls$batch_header <- NA_character_
controls$bytes <- file.size(controls$source)
controls$n_unique <- NA_integer_
keys <- pairs <- list()
for (i in seq_len(nrow(controls))) {
  name <- controls$sample_sheet[i]
  if (i %in% adult) {
    run <- controls$public_run[i]
    lab <- remapped[remapped$run==run & remapped$index=="lab",]
    full <- remapped[remapped$run==run & remapped$index=="full",]
    data <- from_public(lab$path,lab$source)
    if (nrow(full)==1L) {
      second <- from_public(full$path,full$source)
      pairs[[run]] <- data.frame(input1=run,input2=run,comparison="same_public_other_reference",
                                compare(data$keys,second$keys))
      saveRDS(second$keys,file.path(out,paste0(run,"_full.rds")))
    }
  } else {
    data <- from_bam(controls$source[i])
    controls$batch_header[i] <- data$batch
    if (controls$group[i]=="GenoEarly") controls$public_run[i] <- data$batch
  }
  stopifnot(length(data$keys)>1000L)
  keys[[name]] <- data$keys
  controls$n_unique[i] <- length(data$keys)
  saveRDS(data,file.path(out,paste0(name,".rds")))
  cat(format(Sys.time()),name,length(data$keys),"distinct fragments\n")
}
# Also measure public mutants in the same windows for 65u2.
mutants <- subset(public,startsWith(public_name,"H2AK119ubLateMut"))
for (run in mutants$run_accession) {
  lib <- remapped[remapped$run==run & remapped$index=="lab",]
  d <- from_public(lib$path,lib$source)
  saveRDS(d$raw,file.path(out,paste0(run,"_mutant.rds")))
}
write_precise(controls,file.path(out,"libraries.tsv"))

# 4. A repeated sequencing library should resemble a remap of the
# same public sample. A distinct library can still share animals.
for (i in which(startsWith(controls$group,"Dev"))) {
  for (j in which(startsWith(controls$group,"Geno"))) {
    a <- controls$sample_sheet[i]
    b <- controls$sample_sheet[j]
    label <- paste(controls$group[i],controls$group[j],sep="_vs_")
    pairs[[paste(a,b)]] <- data.frame(input1=a,input2=b,comparison=label,compare(keys[[a]],keys[[b]]))
  }
}
matches <- do.call(rbind,pairs)
print(aggregate(cbind(overlap_smaller,fraction_unoriented)~comparison,matches,range))
write_precise(matches,file.path(out,"identity.tsv"))
cat("Saved",nrow(matches),"library comparisons in",out,"\n")
