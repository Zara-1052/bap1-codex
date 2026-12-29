# 45_acquisition/section_45e_cage.R
# Could a peak mark a transcription start missed by gene annotation?
# Unit: one robust FANTOM5 peak and a listed cerebellar sample.
# Inputs: UCSC mm10 CAGE bigBed if available, otherwise its chromosome
# tables with sample-level TPM under work/retained/acquisition/cage.
# Outputs: 45_acquisition/tables/{cage.rds,cage_files.tsv,cage_samples.tsv}
# Working directory: research/R
# Rscript 45_acquisition/section_45e_cage.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
bigbed <- file.path(work,"downloads/acquisition/mm10.cage_peak.bb")
retained <- file.path(work,"retained/acquisition/cage")
tables <- "45_acquisition/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
autosomes <- paste0("chr",19:1)
data.table::setDTthreads(2L)

# 1. The source score is a text table. Read the named samples and TPM.
# Treat an unlisted value as unknown, including at a peak with other calls.
score_pattern <- paste0(">(cerebell(?:um|ar granule cells), [^<]+?)</A></TD>",
                        "<TD [^>]*abbr='([0-9]+)'>([0-9.]+)</TD>")
decode_peak <- function(entry) {
  fields <- stringr::str_split_fixed(entry[[3]],"\t",6)
  peak <- data.frame(start=entry[[1]],end=entry[[2]],label=fields[1,1],strand=fields[1,3],
                     thick_start=as.integer(fields[1,4]),thick_end=as.integer(fields[1,5]))
  found <- stringr::str_match_all(fields[1,6],score_pattern)[[1]]
  if (nrow(found) != stringr::str_count(fields[1,6],fixed_pattern)) stop("Unparsed CAGE signal at ",peak$label)
  if (!nrow(found)) return(peak)
  tpm <- as.numeric(found[,4])
  stopifnot(!anyDuplicated(found[,2]),all(tpm>=0),all(abs(100*tpm-as.numeric(found[,3]))<=1.001))
  data.frame(peak,as.list(setNames(tpm,found[,2])),check.names=FALSE)
}
fixed_pattern <- stringr::fixed(">cerebell")
read_bigbed <- function(db,chr) {
  length_chr <- reticulate::py_to_r(db$chroms(chr))
  stopifnot(length_chr==GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)[chr])
  blocks <- list()
  for (start in seq(0L,length_chr-1L,by=3000000L)) {
    end <- min(start+3000000L,length_chr)
    entries <- reticulate::py_to_r(db$entries(chr,as.integer(start),as.integer(end)))
    rows <- Filter(function(entry) entry[[1]]>=start,entries)
    if (length(rows)) blocks[[length(blocks)+1L]] <- bind_rows(lapply(rows,decode_peak))
  }
  bind_rows(blocks) %>% mutate(chrom=chr,.before=1)
}

# 2. Preserve source chromosome order. In the supplied-input branch the
# original source labels are already column names. Verify every interval.
if (file.exists(bigbed)) {
  cat("Decoding",bigbed,digest::digest(file=bigbed,algo="sha256"),"\n")
  db <- reticulate::import("pyBigWig",convert=FALSE)$open(bigbed)
  stopifnot(reticulate::py_to_r(db$isBigBed()))
  print(reticulate::py_to_r(db$SQL()))
  parts <- lapply(autosomes,function(chr) read_bigbed(db,chr))
  db$close()
} else {
  cat("Using retained sample-level tables. BigBed decoding not repeated.\n")
  parts <- lapply(autosomes,function(chr) read_parquet(file.path(retained,paste0(chr,".parquet"))))
}
summaries <- lapply(parts,function(x) {
  stopifnot(!is.unsorted(x$start),!anyDuplicated(x[c("start","end","strand")]),
    all(x$strand %in% c("+","-")), all(x$start<=x$thick_start & x$thick_start<x$thick_end & x$thick_end<=x$end))
  fields <- grep("^cerebell",names(x),value=TRUE)
  data.frame(chrom=x$chrom[1],peaks=nrow(x),columns=length(fields),
             listed=sum(rowSums(!is.na(x[fields]))>0))
})
raw <- bind_rows(parts)
labels <- sort(grep("^cerebell",names(raw),value=TRUE),method="radix")
values <- as.matrix(raw[labels])
pattern <- paste0("^(cerebellum|cerebellar granule cells), (?:embryo |neonate )?(adult|[EN][0-9]+)",
                  "(?:, biol_rep([0-9]+) \\(([^)]+)\\))?[.](CNhs[0-9]+)[.](.+)$")
tokens <- stringr::str_match(labels,pattern)
if (anyNA(tokens[,1])) stop("Unknown sample label ",labels[which(is.na(tokens[,1]))[1]])
samples <- data.frame(label=labels,code=tokens[,6],key=tokens[,7],
   group=ifelse(tokens[,2]=="cerebellum","whole","granule"),age=tokens[,3],rep=tokens[,4],abbrev=tokens[,5],
   detected=colSums(!is.na(values)),above1=colSums(values>=1,na.rm=TRUE),above5=colSums(values>=5,na.rm=TRUE),
   row.names=NULL)
stopifnot(!anyDuplicated(samples$code))
print(samples[c("code","group","age","rep","detected","above1","above5")])

# 3. The broader site annotation uses any TPM ≥1. Keep the maxima
# and number of positive replicates within each group for narrower tests.
cage <- raw[setdiff(names(raw),labels)]
cage$listed <- rowSums(!is.na(values))>0
cage$positive <- rowSums(values>=1,na.rm=TRUE)>0
groups <- split(seq_len(nrow(samples)),paste(samples$group,samples$age,sep="_"))
for (name in names(groups)) {
  signal <- raw[labels[groups[[name]]]]
  cage[[paste0(name,"_max")]] <- do.call(pmax,c(unname(as.list(signal)),list(na.rm=TRUE)))
  cage[[paste0(name,"_above1")]] <- rowSums(signal>=1,na.rm=TRUE)
}
saveRDS(cage,file.path(tables,"cage.rds"))
data.table::fwrite(bind_rows(summaries),file.path(tables,"cage_files.tsv"),sep="\t")
data.table::fwrite(samples,file.path(tables,"cage_samples.tsv"),sep="\t",na="NA")
cat(nrow(cage),"peaks,",sum(cage$listed),"listed,",sum(cage$positive),"positive in",tables,"\n")
