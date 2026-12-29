# 48_nsd/section_48i_cortical_sources.R
# Which Nsd1 perturbation measurements can we use independently of Bap1?
# Unit: one GEO library or a merged signal file from the same series.
# Inputs: GSE212847 SOFT record, six child series, saved response headers,
# local mm9 BigWigs and archived supplement access logs.
# Outputs: 48_nsd/tables/nsd_*.tsv, cohort.tsv and supplement_attempts.tsv
# Working directory: research/R
# Rscript 48_nsd/section_48i_cortical_sources.R

suppressPackageStartupMessages(library(dplyr))
source("shared/geo_records.R")
source("shared/formats.R")
source("shared/precision.R")
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/inside_genes")
tables <- "48_nsd/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
study <- "GSE212847"
soft <- file.path(folder,paste0(study,".soft"))
geo <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
access <- "../investigations/nsd_check/logs"
data.table::setDTthreads(1L)

# 1. The sample records identify the six cortical libraries, but the
# processed CG tracks were submitted at the level of the series.
text <- readLines(soft,warn=FALSE)
records <- geo_samples(soft)
stopifnot(paste("^SERIES =",study) %in% text)
manifest <- data.frame(source=paste0(geo,study,"&targ=all&form=text&view=full"),
                       file=basename(soft),size=file.size(soft),sha256=file_sha(soft))
one_record <- function(gsm) {
  x <- records[[gsm]]
  items <- function(key) paste(geo_values(x,key),collapse=" | ")
  links <- grep("^!Sample_supplementary_file_[0-9]+ = ",x,value=TRUE)
  url <- if (length(links)) sub("^.*? = ","",links) else "NONE"
  url <- sub("^ftp:","https:",url)
  data.frame(gsm,title=geo_field(x,"title"),description=items("characteristics_ch1"),
     processing=items("data_processing"),accession=items("series_id"),file=basename(url),url)
}
samples <- bind_rows(lapply(names(records),one_record))
cohort <- samples %>% filter(gsm %in% paste0("GSM",6556615:6556620)) %>%
  mutate(group=if_else(grepl("_ctrl_",title),"ncwt","ncko"),
         sex=sub(".*Sex: ([MF]).*","\\1",description),rep=as.integer(sub(".*biorep","",title)))
stopifnot(nrow(cohort)==6L,all(grepl("cerebral cortex",cohort$description)),
          all(grepl("time: 8 week",cohort$description)),all(grepl("mm9",cohort$processing)),
          all(grepl("GSE212845",cohort$accession)),all(table(cohort$group,cohort$rep)==1L),
          all(table(cohort$group,cohort$sex)[,"M"]==1L))
print(cohort[c("gsm","title","group","sex","rep","file")])
write_precise(samples,file.path(tables,"nsd_inventory.tsv"))
write_precise(manifest,file.path(tables,"nsd_source.tsv"))
write_precise(cohort,file.path(tables,"cohort.tsv"))

# 2. Resolve file links and enumerate both the targeting and the CG
# candidates before using the two files actually present. Preserve
# missing samples and unselected series in the source inventory.
series <- sub(".*SuperSeries of: ","",grep("^!Series_relation = SuperSeries of: GSE",text,value=TRUE))
stopifnot(length(series)==6L,!anyDuplicated(series))
metadata <- file.path(folder,paste0(series,".meta"))
subseries <- data.frame(series,url=paste0(geo,series,"&targ=self&form=text&view=full"),
                        file=basename(metadata),sha256=vapply(metadata,file_sha,""))
supplements <- bind_rows(lapply(seq_along(series),function(i) {
  x <- readLines(metadata[i],warn=FALSE)
  stopifnot(paste("^SERIES =",series[i]) %in% x)
  title <- sub("^!Series_title = ","",grep("^!Series_title = ",x,value=TRUE))
  addresses <- sub("^!Series_supplementary_file = ","",grep("^!Series_supplementary_file = ",x,value=TRUE))
  if (!length(addresses)) return(NULL)
  stopifnot(length(title)==1L)
  data.frame(series=series[i],title,url=sub("^ftp:","https:",addresses),file=basename(addresses))
}))
write_precise(subseries,file.path(tables,"nsd_subseries.tsv"))
write_precise(supplements,file.path(tables,"nsd_supplements.tsv"))
candidates <- supplements %>% filter(series=="GSE212843" | (series=="GSE212845" & grepl("_CG_",file)))
# Last-Modified is available from archived HTTP headers only. Recover
# byte counts from the separate size log and verify both CG files locally.
headers <- read.delim("../investigations/inside_genes/results/nsd_sizes.tsv")
size_log <- readLines("../logs/nsd_sizes.log")
listed <- read.table(text=grep("[.]bw +[0-9]+$",size_log,value=TRUE),col.names=c("file","size"))
sizes <- candidates %>% select(series,file,url) %>%
   left_join(listed,by="file",relationship="one-to-one") %>%
   left_join(select(headers,file,modified),by="file",relationship="one-to-one")
stopifnot(!anyNA(sizes),all(startsWith(sizes$url,"https://ftp.ncbi.nlm.nih.gov/")))
print(sizes %>% group_by(series) %>% summarise(files=n(),bytes=sum(size)))
write_precise(sizes,file.path(tables,"nsd_sizes.tsv"))

# 3. Inspect actual intervals and the chromosome header. The two
# tracks each combine three replicates. No per-animal counts are
# recoverable from a merged file by trusting the filename alone.
chosen <- filter(sizes,series=="GSE212845")
stopifnot(nrow(chosen)==2L)
inspect_track <- function(i) {
  row <- chosen[i, ]
  path <- file.path(folder,row$file)
  receipt <- jsonlite::fromJSON(sub("[.]bw$",".json",path))
  track <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(track$close())
  stopifnot(reticulate::py_to_r(track$isBigWig()),row$url==receipt$url,row$size==file.size(path))
  lengths <- unlist(reticulate::py_to_r(track$chroms()))
  stopifnot(lengths["chr1"]==197195432)
  region <- read_bigwig(path,"chr1",3000000L,3300000L)
  stopifnot(nrow(region)>0L)
  print(head(region,4))
  data.frame(file=row$file,bytes=file.size(path),url=row$url,modified=row$modified,
     sha256=file_sha(path),chroms=length(lengths),chr1=unname(lengths["chr1"]),prefix="chr1")
}
files <- bind_rows(lapply(1:2,inspect_track))
write_precise(files,file.path(tables,"nsd_cg_download.tsv"))

# 4. The alternate regional workbooks were sought because a merged
# score might be coarse. Distinguish a response from a valid workbook.
history <- lapply(c("supplements","europe_1","europe"),function(name) {
  log <- readLines(file.path(access,paste0(name,".log")),warn=FALSE)
  attempts <- grep("^https://",log,value=TRUE)
  data.frame(source=name,url=sub(" .*","",attempts),status=as.integer(sub("^[^ ]+ ([0-9]+).*","\\1",attempts)),
     diagnostic=sub("^[^ ]+ [0-9]+ *","",attempts))
})
write_precise(bind_rows(history),file.path(tables,"supplement_attempts.tsv"))
cat(nrow(samples),"GEO rows and",nrow(files),"merged CG files in",tables,"\n")
