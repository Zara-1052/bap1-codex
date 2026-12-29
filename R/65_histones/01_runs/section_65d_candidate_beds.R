# 65_histones/01_runs/section_65d_candidate_beds.R
# Which replicate sets could have generated the laboratory histone intervals?
# Unit    A SEACR file, shared genomic segment, or distinct-file merged extent.
# Inputs  Eleven candidate DPA sample sheets and the subtracted peak BEDs.
# Outputs 65_histones/01_runs/consensus/{sheets.tsv,missing.tsv,peaks.rds,
#         by_sheet.rds,construction.tsv} and the retained BED source key.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65d_candidate_beds.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
out <- "65_histones/01_runs/consensus"
dir.create(out,showWarnings=FALSE)
work <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir")
dpa <- file.path(work,"DPA/samplesheets")
peak_root <- file.path(work,"Func_annotation_v2/subtracted_bedfiles")
sheets <- c(ub="K119ubsamples_instance.csv",ub4="K119ubsamples_instance_v3.csv",
  ac="K27acsamples_instance.csv",me3="K27me3samples_instance.csv",
  p12ub="P12_K119ubsamples_instance.csv",p12ub_old="K119ubsamples_P12_08052025.csv",
  p12ac="K27acsamples_P12_08052025.csv",p12ac3="P12_K27acsamples_instance.csv",
  p12me3="P12_K27me3samples_instance.csv",juan="Juan_K27acsamples_instance.csv",
  development="earlylate_K119ub_samples_instance.csv")
data.table::setDTthreads(1L)

# 1. Retain the original sample order, even when an accession
# carries a different replicate number across releases. The P12
# fallback using the same basename was allowed in the window
# comparison. Keep it separate from the strict sheet paths.
read_sheet <- function(label) {
  path <- file.path(dpa,sheets[[label]])
  x <- read.csv(path,fileEncoding="UTF-8-BOM",strip.white=TRUE)
  x <- x[!is.na(x$SampleID) & nzchar(trimws(x$SampleID)),]
  d <- data.frame(sheet=label,name=sheets[[label]],row=seq_len(nrow(x)),
       id=trimws(x$SampleID),mark=trimws(x$Factor),group=trimws(x$Condition),
       replicate=x$Replicate,bam=trimws(x$bamReads),peak=trimws(x$Peaks))
  d$present <- file.exists(d$peak)
  d$bam_present <- file.exists(d$bam)
  alternative <- file.path(peak_root,"P12",basename(d$peak))
  d$window_path <- ifelse(d$present,d$peak,ifelse(file.exists(alternative),alternative,NA_character_))
  d
}
registry <- do.call(rbind,lapply(names(sheets),read_sheet))
print(with(registry,table(sheet,present)))
write_precise(registry,file.path(out,"sheets.tsv"))
write_precise(subset(registry,!present | !bam_present),file.path(out,"missing.tsv"))
paths <- unique(na.omit(registry$window_path))
peaks <- setNames(lapply(paths,read_bed),paths)
saveRDS(peaks,file.path(out,"peaks.rds"))
write_precise(data.frame(path=paths,md5=unname(tools::md5sum(paths)),
  intervals=vapply(peaks,nrow,integer(1))),file.path(out,"source_key.tsv"))

# 2. Compare the Methods definition with the earlier audit's
# DiffBind approximation. The first requires support at each
# base, within genotype. The second requires two files touching
# any part of the merged extent. bedtools joins touching ends.
# A separate version emulates the strict overlap seen in 65a3.
consensus <- function(x) {
  input <- setNames(peaks[x$window_path],x$id)
  stopifnot(!anyDuplicated(x$id),!anyNA(x$window_path))
  by_group <- split(input,factor(x$group,levels=unique(x$group)))
  support <- lapply(by_group,shared_bases,minimum=2L)
  shared <- union_extent(do.call(rbind,support))
  wide <- lapply(support,function(z) z[z$end-z$start>=150L,])
  filtered <- union_extent(do.call(rbind,wide))
  pool <- data.table::rbindlist(input,idcol="sample")
  merged <- union_extent(pool,by_sample=TRUE)
  extent <- subset(merged,files>=2L,select=c(chr,start,end))
  strict <- data.table::copy(pool[chr!="chrM"])
  data.table::setorder(strict,chr,start,end)
  strict[,last:=data.table::shift(cummax(end)),by=chr]
  strict[,group_id:=cumsum(is.na(last) | start>=last)]
  strict <- strict[,.(chr=chr[1L],start=min(start),end=max(end),files=uniqueN(sample)),by=group_id]
  native <- as.data.frame(strict[files>=2L,.(chr,start,end)])
  list(files=x,groups=support,wide=wide,shared=shared,filtered=filtered,extent=extent,native=native)
}
adult <- subset(registry,sheet=="ub")
print(adult[c("id","group","replicate")])
first <- consensus(adult)
print(vapply(first[c("shared","filtered","extent","native")],nrow,integer(1)))

# 3. Rebuild competing subsets of the adult H2AK119ub files and
# the other sheets that have complete peak support. A missing BAM
# precludes a complete historical replay even if its peaks survive.
choices <- split(registry,registry$sheet)
choices$ub_first8 <- head(adult,8L)
choices$ub_without_P56 <- subset(adult,!id %in% c("P56ctrl","P56mut"))
choices$ub_51_60 <- subset(adult,!id %in% c("P56ctrl","P56mut","P68ctrl","P68mut"))
choices$ub_without_P60 <- subset(adult,!id %in% c("P60ctrl1","P60mut1","P60ctrl2","P60mut2"))
selected <- summary <- list()
for (label in names(choices)) {
  x <- choices[[label]]
  if (anyNA(x$window_path)) {
    cat("Unavailable peak set",label,sum(is.na(x$window_path)),"missing\n")
    next
  }
  d <- if (label=="ub") first else consensus(x)
  selected[[label]] <- d
  summary[[label]] <- data.frame(label,n=nrow(x),sheet_paths=all(x$present),bams=all(x$bam_present),
      shared=nrow(d$shared),filtered=nrow(d$filtered),extent=nrow(d$extent),strict=nrow(d$native))
  print(summary[[label]])
}
saveRDS(selected,file.path(out,"by_sheet.rds"))
write_precise(do.call(rbind,summary),file.path(out,"construction.tsv"))
cat("Saved all proposed replicate and interval combinations in",out,"\n")
