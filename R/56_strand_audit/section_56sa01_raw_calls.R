# 56_strand_audit/section_56sa01_raw_calls.R
# Can the four pilot mice be recounted independently from the Bismark coverage files?
# Unit: one strand record at a one-based Bismark coordinate, then a zero-based mm10 key.
# Inputs: 01e sample registry and the four compressed pilot .cov files plus Bismark summaries.
# Outputs: raw/<mouse>/chr*.rds and tables/raw_libraries.tsv, raw_autosomes.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa01_raw_calls.R

source("56_strand_audit/audit_inputs.R")
dir.create(strand_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(strand_history,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
files <- read.delim("01_measurements/tables/wgbs_samples.tsv")
report <- read_methylation_report()
stopifnot(!anyDuplicated(files$sample_id),setequal(files$sample_id,donors))
print(report[c("sample","Methylated CpGs","Unmethylated CpGs")])

# 1. Check all six input fields and count every chromosome in the
# comparison to the library QC. Rows carry C and T calls on a single
# side. Keep the counts even when a rounded percentage is available.
collect_library <- function(sample) {
  registration <- files[files$sample_id==sample,]
  source <- registration$file
  if (!file.exists(source)) source <- file.path(bismark,"methylation_calls/methylation_coverage",basename(source))
  stopifnot(file_sha(source)==registration$sha256)
  calls <- data.table::fread(source,header=FALSE,sep="\t",showProgress=FALSE,
                            col.names=c("chr","start","end","pct","m","u"))
  depth <- calls$m+calls$u
  error <- abs(calls$pct-100*calls$m/depth)
  invalid <- which(calls$start!=calls$end | calls$m<0L | calls$u<0L | depth<=0L | error>1e-6)
  if (length(invalid)) {
    print(calls[invalid[1]])
    stop("Invalid coverage record for ",sample)
  }
  qc <- report[report$sample==sample,]
  stopifnot(nrow(calls)==registration$n_rows,!anyNA(calls),sum(calls$m)==qc[["Methylated CpGs"]],
            sum(calls$u)==qc[["Unmethylated CpGs"]])

  # 2. The site coordinate of the plus C is start minus one. A call
  # on the other strand is reported one base later. Do not shift it
  # onto the forward C until both candidate coordinates are defined.
  dir.create(dirname(source_record(sample,"chr1")),recursive=TRUE,showWarnings=FALSE)
  by_chr <- split(seq_len(nrow(calls)),calls$chr)
  summary <- list()
  for (chr in autosomes) {
    j <- by_chr[[chr]]
    x <- data.frame(pos=calls$start[j]-1L,m=calls$m[j],u=calls$u[j])
    stopifnot(!anyDuplicated(x$pos),min(x$pos)>=0)
    saveRDS(x,source_record(sample,chr))
    summary[[chr]] <- data.frame(sample,chrom=chr,rows=nrow(x),modified=sum(x$m),unmodified=sum(x$u))
  }
  auto <- dplyr::bind_rows(summary)
  totals <- data.frame(sample,sha256=registration$sha256,rows=nrow(calls),modified=sum(calls$m),
            unmodified=sum(calls$u),max_percent_error=max(error),autosomal=sum(auto$rows),
            non_autosomal=nrow(calls)-sum(auto$rows))
  print(totals)
  list(totals=totals,counts=auto)
}
pieces <- parallel::mclapply(donors,collect_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(donors[bad[1]]," ",pieces[[bad[1]]])
library_totals <- dplyr::bind_rows(lapply(pieces,"[[","totals"))
counts <- dplyr::bind_rows(lapply(pieces,"[[","counts"))
write_precise(library_totals,file.path(strand_tables,"raw_libraries.tsv"))
write_precise(counts,file.path(strand_tables,"raw_autosomes.tsv"))
cat("Saved",sum(counts$rows),"autosomal cytosine records in 56_strand_audit/raw\n")
