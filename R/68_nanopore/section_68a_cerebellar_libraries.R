# 68_nanopore/section_68a_cerebellar_libraries.R
# How many independent cerebella do the four processed nanopore tables represent?
# Unit: GEO sample, linked to one animal, two archive runs and one processed BED.
# Inputs: retained GSE279860 SOFT, BEDs, SRA and ENA listings, mm39 reference and chains.
# Outputs: 68_nanopore/tables/{samples,downloads}.tsv
# Working directory: research/R
# Rscript 68_nanopore/section_68a_cerebellar_libraries.R

suppressPackageStartupMessages(library(dplyr))
source("68_nanopore/nano_inputs.R")
tables <- nano_tables
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
soft <- readLines(file.path(nano_downloads,"GSE279860.soft"),warn=FALSE)
listing <- read.delim(file.path(nano_downloads,"filelist.txt"))
ucsc <- "https://hgdownload.soe.ucsc.edu/goldenPath/"
geo <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279860/suppl/filelist.txt"
query <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279860&targ=all&form=text&view=full"
sra <- "https://www.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA1144670"
ena <- paste0("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1144670&result=read_run",
  "&fields=sample_accession,experiment_accession,run_accession,read_count,base_count,",
  "submitted_format,submitted_bytes,submitted_ftp,fastq_bytes,sra_bytes&format=tsv")

# 1. Identify mice and technical repeats before looking at read depth.
# Confirm the reference and sex from the submitted records and the
# shared donor through BioSample rather than assuming four animals.
records <- split(soft,cumsum(startsWith(soft,"^SAMPLE = ")))[-1]
samples <- lapply(records,function(x) {
  sample <- sub("^\\^SAMPLE = ","",x[1])
  field <- function(key) soft_values(x,key)
  file <- field("supplementary_file_1")
  name <- basename(file)
  matched <- regmatches(name,regexec(paste0("^",sample,"_CBM_([23])_rep([12])[.]masked[.]bed[.]gz$"),name))[[1]]
  stopifnot(length(matched)==3L)
  mouse <- as.integer(matched[2])
  tech <- as.integer(matched[3])
  stopifnot(field("title")==sprintf("Nanopore whole genome cytosine modifications (CBM%d_%d)",mouse,tech),
            field("source_name_ch1")=="Cerebellum",all(c("Sex: Female","age: 8 weeks") %in% field("characteristics_ch1")),
            "Assembly: mm39" %in% field("data_processing"))
  relation <- field("relation")
  experiments <- sort(sub("^.*=","",relation[startsWith(relation,"SRA:")]))
  biosample <- basename(relation[startsWith(relation,"BioSample:")])
  stopifnot(length(experiments)==2L,length(biosample)==1L)
  data.frame(sample,mouse,tech,name,bytes=listing$Size[match(name,listing$Name)],url=sub("^ftp://","https://",file),
       biosample,sra_a=experiments[1],sra_b=experiments[2],characteristics=paste(field("characteristics_ch1"),collapse=" | "),
       description=paste(field("description"),collapse=" | "))
}) %>% bind_rows()
stopifnot(identical(samples$sample,nano_ids),all(paste(samples$mouse,samples$tech,sep="_")==library_ids),
          n_distinct(samples$biosample)==2L,all(tapply(samples$biosample,samples$mouse,n_distinct)==1L))
print(select(samples,sample,mouse,tech,biosample,sra_a,sra_b))
write_precise(samples,file.path(tables,"samples.tsv"))

# 2. The two liftOver directions have separate checksums. Only one
# occurred in its retained UCSC checksum list. Keep missing author MD5
# distinct from a locally calculated digest for a retained file.
sources <- list(hash_input("GSE279860.soft",query),hash_input("filelist.txt",geo))
for (j in 1:4) {
  info <- hash_input(samples$name[j],samples$url[j])
  stopifnot(info$bytes==samples$bytes[j])
  sources[[info$name]] <- info
}
files <- c("mm10ToMm39.over.chain.gz","mm39ToMm10.over.chain.gz","mm39.2bit")
codes <- c("mm10/liftOver","mm39/liftOver","mm39/bigZips")
for (j in 1:3) {
  table <- paste0(sub("/","_",codes[j]),"_md5.txt")
  base <- paste0(ucsc,codes[j],"/")
  sources[[table]] <- hash_input(table,paste0(base,"md5sum.txt"))
  lines <- readLines(file.path(nano_downloads,table))
  values <- strsplit(trimws(lines),"[[:space:]]+")
  match <- vapply(values,function(z) identical(tail(z,1),files[j]),TRUE)
  if (!any(match)) stopifnot(files[j]=="mm10ToMm39.over.chain.gz")
  checksum <- if (any(match)) values[[which(match)[1]]][1] else NA_character_
  sources[[files[j]]] <- hash_input(files[j],paste0(base,files[j]),checksum)
}
sources$sra <- hash_input("sra_runinfo.csv",sra)
sources$ena <- hash_input("ena_runs.tsv",ena)
inventory <- bind_rows(sources)
print(select(inventory,name,bytes,md5_provided))
write_precise(inventory,file.path(tables,"downloads.tsv"))
cat("Saved",nrow(inventory),"retained input identities in",tables,"\n")
