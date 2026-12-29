# 69_strand_index/section_69c_purkinje_runs.R
# Which Purkinje libraries measure total and oxidative BS retention?
# Unit: a public sequencing run, plus the retained portion of its first mate.
# Inputs: local NCBI run XML, ENA accession and FASTQ reports, four R1 prefixes.
# Outputs: 69_strand_index/tables/{ncbi_runs,prefixes,run_identities}.tsv
# Working directory: research/R
# Rscript 69_strand_index/section_69c_purkinje_runs.R

suppressPackageStartupMessages({library(xml2);library(dplyr)})
source("shared/geo_records.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- file.path(work,"downloads/tet_reference")
tables <- "69_strand_index/tables"
dir.create(tables,showWarnings=FALSE,recursive=TRUE)
read_report <- function(name) data.table::fread(file.path(folder,name),data.table=FALSE,nThread=1L,
                                      na.strings=c("NA",""),integer64="double")
accessions <- read_report("accession.tsv")
mates <- read_report("fastq.tsv")
runs <- paste0("SRR13665",c(299,300,291,297,292,298))
assay <- rep(c("OxBS-Seq","BS-Seq"),3)
mouse <- rep(c("TKO","WT1","WT2"),each=2)
prefix_bytes <- 360000000L
xml <- read_xml(file.path(folder,"run.xml"))

# 1. Recover compressed archive information and the original R1/R2
# filenames. Keep NCBI archive MD5 apart from individual ENA MD5s.
read_entry <- function(entry) {
  run <- xml_attr(entry,"accession")
  files <- xml_find_all(entry,".//SRAFile")
  normalized <- files[xml_attr(files,"semantic_name") %in% "SRA Normalized"]
  original <- files[xml_attr(files,"supertype") %in% "Original"]
  stopifnot(length(normalized)==1L,length(original)==2L)
  url <- xml_attr(normalized,"url")
  stopifnot(url==paste0("https://sra-pub-run-odp.s3.amazonaws.com/sra/",run,"/",run))
  data.frame(run,url,size=as.numeric(xml_attr(normalized,"size")),md5=xml_attr(normalized,"md5"),
             original=paste(sort(xml_attr(original,"filename")),collapse="|"),
             spots=as.numeric(xml_attr(entry,"total_spots")))
}
records <- bind_rows(lapply(xml_find_all(xml,".//RUN"),read_entry))
stopifnot(setequal(records$run,runs),!anyDuplicated(records$run))
joined <- inner_join(records,accessions,by=c(run="run_accession"),keep=TRUE,relationship="one-to-one") %>%
   mutate(cycles=base_count/(2*spots))
stopifnot(nrow(joined)==6L,all(joined$cycles %in% c(76,151)),all(joined$spots==joined$read_count))
write_precise(joined,file.path(tables,"ncbi_runs.tsv"))

# 2. Require P56 and the same treatment and assay order used for
# the two WT references and the triple-knockout comparison in 53v.
identity <- left_join(data.frame(run=runs,mouse,assay),joined,by="run",relationship="one-to-one") %>%
   left_join(mates,by=c(run="run_accession","sample_alias"),relationship="one-to-one")
group <- rep(c("Pcp2-Cre::Tet1-/-/Tet2-/-/Tet3-/- rep1","WT rep1","WT rep2"),each=2)
names_in_record <- paste("Purkinje cell p56",assay,group)
stopifnot(all(mapply(function(pattern,x) grepl(pattern,x,fixed=TRUE),names_in_record,identity$experiment_title)),
          !anyNA(identity$fastq_ftp),all(lengths(strsplit(identity$fastq_ftp,";"))==2L))
identity$prefix <- file.exists(file.path(folder,paste0(identity$run,".prefix")))
print(identity[c("run","sample_alias","mouse","assay","cycles","prefix")])
write_precise(identity,file.path(tables,"run_identities.tsv"))

# 3. Four 76-cycle R1 prefixes were retained. They intentionally
# end within a gzip stream. Confirm the first complete record and
# count bytes without inferring the hash of the missing tail.
prefix <- identity[identity$prefix, ]
prefix_record <- function(i) {
  x <- prefix[i, ]
  run <- x$run
  path <- file.path(folder,paste0(run,".prefix"))
  source <- paste0("https://",strsplit(x$fastq_ftp,";",fixed=TRUE)[[1]][1])
  connection <- gzfile(path,"rt")
  on.exit(close(connection))
  first <- readLines(connection,4L)
  stopifnot(startsWith(first[1],paste0("@",run,".1 ")),startsWith(first[3],"+"),
            nchar(first[2])==x$cycles,nchar(first[4])==x$cycles,
            endsWith(source,paste0(run,"_1.fastq.gz")),file.size(path)==prefix_bytes,
            file.size(path)<as.numeric(sub(";.*","",x$fastq_bytes)))
  data.frame(run,source,prefix_bytes=file.size(path),sha256=file_sha(path))
}
prefixes <- bind_rows(lapply(seq_len(nrow(prefix)),prefix_record))
write_precise(prefixes,file.path(tables,"prefixes.tsv"))
cat(nrow(joined),"public runs and",nrow(prefixes),"retained R1 prefixes recorded in",tables,"\n")
