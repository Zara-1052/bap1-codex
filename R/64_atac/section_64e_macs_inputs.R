# 64_atac/section_64e_macs_inputs.R
# Which sample peak files were recovered, and how did the laboratory subtract the blacklist?
# Unit    One MACS2 call or surviving segment from each of twelve adult libraries.
# Inputs  64a peak-file map, archived all-fragment MACS2 tables and lab blacklist.
# Outputs 64_atac/tables/{peak_files,macs_support,copy_identity}.tsv, rebuilt_ctrl2.tsv.gz and peak_sets.rds.
# From research/R in mariner_env run   Rscript 64_atac/section_64e_macs_inputs.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
out <- "64_atac/tables"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
macs <- Sys.getenv("ATAC_MACS","/data/rs_256/atac_workdir/macs2.narrow.all.frag.aug18")
paths <- read.delim(file.path(out,"input_paths.tsv"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
blacklist <- read_bed(file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed"))
paths <- paths[order(libraries$replicate,libraries$genotype),]
data.table::setDTthreads(1L)

# 1. These .xls files are tab-separated MACS2 text reports. The
# first column after chromosome is 1-based. Convert it once to BED.
# Keep the all-fragment BAM and duplicate policy from the command.
read_macs <- function(path) {
  metadata <- readLines(path,n=24L)
  command <- grep("^# Command line",metadata,value=TRUE)
  input <- sub(".* -t ([^ ]+) .*","\\1",command)
  total <- as.integer(sub(".*: ","",grep("total fragments in treatment",metadata,value=TRUE)))
  d <- as.integer(sub(".*= ","",grep("^# d =",metadata,value=TRUE)))
  counts <- data.table::fread(path,skip="chr\tstart",data.table=FALSE,check.names=FALSE)
  stopifnot(length(total)==1L,length(d)==1L,all(counts$length==counts$end-counts$start+1L))
  calls <- with(counts,data.frame(chr,start=start-1L,end,name,
    score=as.integer(counts[["-log10(qvalue)"]]*10),strand=".",fe=fold_enrichment,
    p=counts[["-log10(pvalue)"]],q=counts[["-log10(qvalue)"]],summit=abs_summit-start))
  list(bed=calls,total=total,d=d,input=input,command=command,minimum=min(counts$pileup),
       lower=quantile(counts$pileup,.01,names=FALSE))
}

# 2. Check partial subtraction and complete removal separately.
# Even one clipped control peak distinguishes the two operations.
records <- support <- copies <- peaks <- list()
for (i in seq_len(nrow(paths))) {
  row <- paths[i,]
  id <- sub("^ATAC","",row$library)
  name <- basename(row$peak)
  xls <- file.path(macs,sub("_peaks.narrowPeak_subtracted.bed$","_peaks.xls",name))
  available <- if (row$at_sheet_path) read_bed(row$peak,TRUE) else NULL
  record <- data.frame(SampleID=id,peaks_file=name,subtracted_present=row$at_sheet_path,
    xls_present=file.exists(xls),xls_total_fragments=NA_integer_,xls_d=NA_integer_,
    xls_cmd_input=NA_character_,xls_peaks=NA_integer_,xls_after_blacklist_subtract=NA_integer_,
    subtracted_rows=if (is.null(available)) NA_integer_ else nrow(available),
    rows_identical_coords_and_name=NA_integer_)
  if (file.exists(xls)) {
    original <- read_macs(xls)
    subtracted <- subtract_mask(original$bed,blacklist)
    trimmed <- subtracted$partial
    record$xls_total_fragments <- original$total
    record$xls_d <- original$d
    record$xls_cmd_input <- original$input
    record$xls_peaks <- nrow(original$bed)
    record$xls_after_blacklist_subtract <- nrow(trimmed)
    if (!is.null(available)) {
      key <- function(x) paste(bed_key(x),x$name)
      record$rows_identical_coords_and_name <- length(intersect(key(trimmed),key(available)))
    } else {
      write_precise(trimmed,file.path(out,"rebuilt_ctrl2.tsv.gz"))
      available <- trimmed[c(bed_fields,"name")]
    }
    support[[id]] <- data.frame(library=row$library,command=original$command,
      source_bam_present=file.exists(original$input),pileup_min=original$minimum,
      pileup_p01=original$lower,touched=length(subtracted$touched),partial=nrow(trimmed),
      whole=nrow(subtracted$whole),whole_matches=length(intersect(bed_key(available),bed_key(subtracted$whole))))
  }
  if (is.null(available)) stop("No available peak source for ",row$library)
  # 3. The Ctr2 location named in the sheet is missing. Test the later
  # copy using every coordinate and peak name before trusting it.
  if (row$at_copy) {
    second <- read_bed(row$raw_copy,TRUE)
    equal <- identical(available[order(available$name),]$name,second[order(second$name),]$name) &&
      setequal(paste(bed_key(available),available$name),paste(bed_key(second),second$name))
    copies[[id]] <- data.frame(library=row$library,copy=row$raw_copy,records=nrow(second),
      same_coordinates_and_names=equal,byte_identical=if (row$at_sheet_path)
        unname(tools::md5sum(row$peak)==tools::md5sum(row$raw_copy)) else NA)
  }
  peaks[[id]] <- available[bed_fields]
  records[[id]] <- record
  cat(id,nrow(available),"segments\n")
}
results <- do.call(rbind,records)
print(results[c("SampleID","xls_peaks","xls_after_blacklist_subtract","rows_identical_coords_and_name")])
write_precise(results,file.path(out,"peak_files.tsv"))
write_precise(do.call(rbind,support),file.path(out,"macs_support.tsv"))
write_precise(do.call(rbind,copies),file.path(out,"copy_identity.tsv"))
saveRDS(peaks,file.path(out,"peak_sets.rds"))
cat("Saved the 12 source interval sets in",out,"\n")
