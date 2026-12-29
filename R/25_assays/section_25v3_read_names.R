# 25_assays/section_25v3_read_names.R
# Why did one old identity table grow to gigabytes?
# Unit: one proper primary read 1 with MAPQ ≥30 in the 25c BAMs.
# Inputs: 20a library key and 16 EC2 alignment files.
# Outputs: tables/revisions/prefix_dictionary/ exact name-frequency summaries,
# examples, and the accession or instrument totals after both repairs.
# No large identifier dictionary is written to disk.
# Working directory: research/R
# Rscript 25_assays/section_25v3_read_names.R

library(data.table)
suppressPackageStartupMessages(library(Rsamtools))
setDTthreads(1L)
out <- "25_assays/tables/revisions/prefix_dictionary"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
registry <- fread("20_fragments/tables/local_bams.tsv")[
  assay=="Ring1B" | (assay=="H2AK119ub" & stage=="P12")]
setorder(registry,sample)
first <- which(registry$sample=="Ring1Bctrl4")
registry <- registry[c(first,setdiff(seq_len(nrow(registry)),first))]
# To repeat one or more completed samples, set BAP1_CHROMATIN_SAMPLES
# to their comma-separated labels. Other samples then require saved
# measurements in this same directory. A normal run reopens all BAMs.
selected <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
repeat_samples <- if (nzchar(selected)) strsplit(selected,",",fixed=TRUE)[[1L]] else registry$sample
stopifnot(length(repeat_samples)>0L,all(repeat_samples %in% registry$sample))
chunk <- 250000L
required <- scanBamFlag(isProperPair=TRUE,isFirstMateRead=TRUE,isUnmappedQuery=FALSE,
                        isSecondaryAlignment=FALSE,isSupplementaryAlignment=FALSE)
criteria <- ScanBamParam(what="qname",flag=required,mapqFilter=30L)

# 25v3.1  Compare three versions of an identity label ----
# An accession followed by a period and spot number gives one label.
# For an instrument followed by colons the period-only rule retains
# the full name. The stored key already contains the entire identifier.
name_versions <- function(query) {
  earlier <- sub("[.].*$","",query)
  repaired <- ifelse(startsWith(earlier,"SRR"),earlier,sub(":.*$","",earlier))
  revised <- ifelse(startsWith(query,"SRR"),sub("[.].*$","",query),sub(":.*$","",query))
  data.table(query,earlier,repaired,revised)
}
example <- function(path) {
  stream <- BamFile(path,yieldSize=2500L)
  open(stream)
  on.exit(close(stream))
  x <- scanBam(stream,param=criteria)[[1L]]$qname
  name_versions(head(x,2L))
}
print(example(registry[sample=="Ring1Bctrl4",bam]))
print(example(registry[sample=="H2AK119ubEarlyCtrl1",bam]))

# 25v3.2  Group the full names exactly without retaining a second copy ----
# The five fields through tile are shared by many names. Store this
# prefix once per tile, and keep the two image coordinates as integers.
# Check every old key by recomposing it, including its punctuation.
# This compression is specific to the observed seven-field names.
read_illumina <- function(names) {
  fields <- tstrsplit(names,":",fixed=TRUE)
  if (length(fields)!=7L) stop("Unexpected query name ",names[1L])
  tile <- do.call(paste,c(fields[1:5],sep=":"))
  x <- as.integer(fields[[6]])
  y <- as.integer(fields[[7]])
  bad <- which(names!=paste(tile,x,y,sep=":"))
  if (length(bad)) stop("Lossy name conversion at ",names[bad[1L]])
  stopifnot(!anyNA(x),!anyNA(y),all(x>=0L),all(y>=0L))
  data.table(tile,x,y)
}

# For these ASCII keys Python's default JSON object uses two quotes,
# a colon and a space, then a comma and space. The outer braces replace
# the final comma and space. Ignore the subsequent quoting by the TSV.
object_bytes <- function(bytes,frequency) {
  sum(as.numeric(bytes)+nchar(as.character(frequency))+6)
}
library_names <- function(path) {
  stream <- BamFile(path,yieldSize=chunk)
  open(stream)
  on.exit(close(stream))
  earlier <- compact <- list()
  n <- 0L
  repeat {
    queries <- scanBam(stream,param=criteria)[[1L]]$qname
    if (!length(queries)) break
    n <- n+1L
    keys <- name_versions(queries)
    if (n==1L) {
      examples <- head(keys,2L)
      accession <- startsWith(queries[1],"SRR")
    }
    stopifnot(all(startsWith(queries,"SRR")==accession),all(keys$repaired==keys$revised))
    compact[[n]] <- keys[,.(reads=.N,shortened=sum(earlier!=repaired)),by=.(repaired,revised)]
    earlier[[n]] <- if (accession) keys[,.(n=.N),by=earlier] else read_illumina(keys$earlier)
  }
  tab <- rbindlist(earlier)
  rebuilt <- rbindlist(compact)[,.(reads=sum(reads),shortened=sum(shortened)),by=.(repaired,revised)]
  if (accession) {
    dictionary <- tab[,.(frequency=sum(n)),by=earlier]
    dictionary[,bytes:=nchar(earlier)]
    from_table <- dictionary[,.(reads=sum(frequency)),by=.(repaired=earlier)]
  } else {
    # Group globally, since identical keys can straddle BAM chunks.
    dictionary <- tab[,.(frequency=.N),by=.(tile,x,y)]
    stopifnot(all(grepl("^[a-zA-Z0-9:]+$",unique(dictionary$tile))))
    dictionary[,bytes:=nchar(tile)+nchar(as.character(x))+nchar(as.character(y))+2L]
    by_tile <- dictionary[,.(reads=sum(frequency)),by=tile]
    from_table <- by_tile[,.(reads=sum(reads)),by=.(repaired=sub(":.*$","",tile))]
  }
  setorder(rebuilt,repaired)
  setorder(from_table,repaired)
  stopifnot(identical(from_table$repaired,rebuilt$repaired),identical(from_table$reads,rebuilt$reads))
  histogram <- dictionary[,.(keys=.N),by=frequency]
  histogram[,reads:=keys*frequency]
  stopifnot(sum(histogram$keys)==nrow(dictionary),sum(histogram$reads)==sum(rebuilt$reads))
  sizes <- data.table(records=sum(rebuilt$reads),shortened=sum(rebuilt$shortened),
       initial_keys=nrow(dictionary),revised_keys=nrow(rebuilt),
       initial_bytes=object_bytes(dictionary$bytes,dictionary$frequency),
       revised_bytes=object_bytes(nchar(rebuilt$revised),rebuilt$reads))
  list(counts=rebuilt,frequency=histogram,sizes=sizes,examples=examples)
}

# 25v3.3  Repeat on each original sample ----
# The identity check preceded the autosome and zero-length exclusions.
# These totals include sex chromosomes. No eligibility or midpoint in
# 25c depends on the label stored in the count table.
checks <- list()
for (i in seq_len(nrow(registry))) {
  sample <- registry$sample[i]
  file <- file.path(out,paste0(sample,".rds"))
  if (sample %in% repeat_samples) {
    cat(format(Sys.time()),"Reading",sample,"\n")
    result <- library_names(registry$bam[i])
    saveRDS(result,file)
  } else {
    if (!file.exists(file)) stop("Missing prior result for ",sample)
    result <- readRDS(file)
    cat(format(Sys.time()),"Using earlier complete measurement for",sample,"\n")
  }
  stopifnot(sum(result$frequency$reads)==result$sizes$records,
            sum(result$frequency$keys)==result$sizes$initial_keys,
            all(result$frequency$frequency*result$frequency$keys==result$frequency$reads))
  print(result$sizes)
  print(result$frequency)
  checks[[sample]] <- result
  gc()
}
for (field in c("counts","frequency","sizes","examples")) {
  tab <- rbindlist(lapply(checks,"[[",field),idcol="sample")
  fwrite(tab,file.path(out,paste0(field,".tsv")),sep="\t")
}
sizes <- rbindlist(lapply(checks,"[[","sizes"),idcol="sample")
print(sizes[,.(libraries=.N,reads=sum(records),initial_keys=sum(initial_keys),
  revised_keys=sum(revised_keys),bytes_before=sum(initial_bytes),bytes_after=sum(revised_bytes)),
  by=.(instrument=startsWith(sample,"Ring1B"))])
cat("Saved read-name frequency and storage comparisons in",out,"\n")
