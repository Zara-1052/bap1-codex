# verification/chromatin/check_26rs.R
# Exact file pairing, interval measurements, event boundaries, top
# ranks and independent direct-base values. Allow 1e-14 relative and
# 1e-14 absolute only on fractional display values and coverage ratios.
# Working directory: research/R
# Rscript verification/chromatin/check_26rs.R

source("verification/chromatin/compare_tables.R")
root <- "26_igg/tables"
out <- file.path(root,"identity")
review <- "../reviews/opus_audit/igg_new"
verified <- fread(file.path(out,"identical.tsv"))
stopifnot(nrow(verified)==3L,all(verified$identical_bytes),
          sum(verified$track=="IgGnegCtrl1")==2L,sum(verified$track=="IgGnegCtrl2")==1L)
labels <- list(characterize_summary="track",isolated_events=c("track","chrom","start","end"),
             top_bins=c("track","chrom","start","end"),top_10kb=c("track","chrom","start","end"))
for (tag in names(labels)) {
  file <- paste0(tag,".tsv",if (tag=="isolated_events") ".gz" else "")
  x <- fread(file.path(out,file))
  y <- fread(file.path(review,"results",file))
  fractions <- grep("frac_|_over_auto|^approx_|share_of",names(x),value=TRUE)
  compare_tables(paste0("26r_",tag),x,y,labels[[tag]],fractions,1e-14,1e-14)
  if (startsWith(tag,"top")) stopifnot(identical(x$start,y$start),identical(x$chrom,y$chrom))
}
# Extract the complete dictionary, including entries too large for
# 32-bit integers, directly from the historical receipt.
lines <- readLines(file.path(review,"logs/characterize.log"))
headers <- grep("^header ",lines,value=TRUE)
raw <- rbindlist(lapply(seq_along(headers),function(i) {
  text <- gsub("'","\"",sub("^header ","",headers[i]))
  values <- jsonlite::fromJSON(text)
  data.table(track=paste0("IgGnegCtrl",i),field=names(values),value=as.numeric(unlist(values)))
}))
compare_tables("26r_headers",fread(file.path(out,"headers.tsv"),integer64="double"),raw,c("track","field"))
events <- fread(file.path(out,"footprints.tsv"))
for (file in c("isolated_event_check.log","isolated_event_check_inline_first_run.log")) {
  observations <- grep("^IgGnegCtrl",readLines(file.path(review,"logs",file)),value=TRUE)
  if (length(observations)!=2L) stop("Check isolated-event report ",file)
  for (line in observations) {
    fields <- strsplit(line," +")[[1L]]
    data <- events[track==fields[1L]]
    stopifnot(data$single==as.numeric(fields[3L]),data$six==as.numeric(fields[5L]),
       round(data$six_height_two,3)==as.numeric(fields[9L]),
       round(data$single_height_two,3)==as.numeric(tail(fields,1L)))
  }
}
bases <- fread(file.path(root,"per_base/totals.tsv"))
checks <- list()
for (j in seq_len(nrow(bases))) {
  file <- paste0(bases$track[j],"_",bases$chrom[j],".rds")
  x <- readRDS(file.path(out,"bins",file))
  y <- readRDS(file.path(root,"per_base",file))
  stopifnot(identical(x,y),sum(y)==bases$total[j])
  checks[[file]] <- data.table(file,bins=length(x),different=sum(x!=y),total=sum(x))
}
result <- rbindlist(checks)
print(result[,.(files=.N,bins=sum(bins),different=sum(different),integrated=sum(total))])
fwrite(result,"verification/chromatin/26s_bases.tsv",sep="\t")
cat("Confirmed every 50 bp IgG area from individual bases.\n")
