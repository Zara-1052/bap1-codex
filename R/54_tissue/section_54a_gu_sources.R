# 54_tissue/section_54a_gu_sources.R
# Which P21 libraries represent whole cortex, and which are sorted neurons?
# Unit: one GEO library, one SRA run, two ENA mates and one processed ratio file.
# Inputs: archived GSE164265 SOFT, transfer receipts, SRA XML, ENA file list,
# article XML and publisher workbook. No download is needed here.
# Outputs: 54_tissue/tables/gu_{control_file,cortex_checked,sequencing,ena}.tsv
# Working directory: research/R
# Rscript 54_tissue/section_54a_gu_sources.R

suppressPackageStartupMessages({library(xml2); library(dplyr)})
source("shared/geo_records.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
geo <- file.path(work,"downloads/ring_dna")
archive <- file.path(work,"downloads/sequence/gu")
tables <- "54_tissue/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
study <- "GSE164265"
soft <- file.path(geo,paste0(study,".soft"))
ids <- paste0("GSM",c(5005415:5005422,5683981:5683988))
labels <- c("WT","3a1KO","3a2KO","3a1dN")
full <- c("Wild type","Dnmt3a1-/-","Dnmt3a2-/-","Dnmt3a1_delta_N")
sheet <- "41588_2022_1063_MOESM3_ESM.xlsx"

# 1. The word BS in the whole-cortex titles can mislead. Read the
# assay and the exact age from the deposited records for both sets.
records <- geo_samples(soft)
stopifnot(any(grepl("/bioproject/PRJNA689766",readLines(soft,warn=FALSE),fixed=TRUE)))
read_gu <- function(i) {
  gsm <- ids[i]
  line <- records[[gsm]]
  field <- function(k) geo_values(line,k)
  traits <- field("characteristics_ch1")
  k <- (i-1L)%%8L %/% 2L+1L
  rep <- 1L+(i-1L)%%2L
  material <- if (i<=8L) "cortex" else "neurons"
  title <- paste(labels[k],if (i<=8L) "Cortex_BS" else "Neuron nuclei_Me",rep,sep="_")
  relation <- paste(field("relation"),collapse=" ")
  experiment <- regmatches(relation,gregexpr("SRX[0-9]+",relation))[[1]]
  stopifnot(identical(title,field("title")),paste("genotype:",full[k]) %in% traits,
     "developmental stage: postnatal day 21" %in% traits,"Genome_build: mm9" %in% field("data_processing"),
     any(grepl("EM-Seq",field("data_processing"))),length(experiment)==1L)
  data.frame(gsm,title,experiment,material,genotype=labels[k],rep,
     emseq_protocol=any(grepl("Enzymatic Methyl-seq",field("extract_protocol_ch1"),fixed=TRUE)))
}
samples <- bind_rows(lapply(seq_along(ids),read_gu))
print(samples)
read_cortex_track <- function(gsm) {
  sample <- records[[gsm]]
  url <- sub("^ftp:","https:",geo_field(sample,"supplementary_file_1"))
  path <- file.path(geo,"geo",basename(url))
  # Only the modification time and the absence of a supplied MD5
  # come from the saved download receipt. Rehash the actual data.
  receipt <- jsonlite::fromJSON(file.path(geo,"geo",paste0(gsm,".json")))
  stopifnot(startsWith(basename(path),gsm),receipt$url==url,receipt$size==file.size(path))
  data.frame(gsm,series=study,file=basename(url),title=geo_field(sample,"title"),
     sample=paste(geo_values(sample,"characteristics_ch1"),collapse=" | "),assembly="mm9",url,
     md5_expected=receipt$md5_expected,size=file.size(path),modified=receipt$modified,sha256=file_sha(path))
}
tracks <- bind_rows(lapply(ids[1:8],read_cortex_track))
write_precise(tracks,file.path(tables,"gu_cortex_checked.tsv"))

# 2. Match the experiment in the SOFT to the run XML before
# assigning raw data to an analysis. Keep accession and both
# versions of the file metadata. No read sequence is inferred.
parse_runs <- function(j) {
  path <- file.path(archive,paste0("runs_",j,".xml"))
  panel <- samples[8*j+1:8, ]
  address <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=",
                    paste(panel$experiment,collapse=","),"&retmode=xml")
  packages <- xml_find_all(read_xml(path),".//EXPERIMENT_PACKAGE")
  bind_rows(lapply(packages,function(p) {
    exp <- xml_find_first(p,"./EXPERIMENT")
    experiment <- xml_attr(exp,"accession")
    gsm <- panel$gsm[match(experiment,panel$experiment)]
    stopifnot(!is.na(gsm),grepl(gsm,paste(xml_text(xml_find_first(exp,"TITLE")),
          xml_attr(xml_find_first(p,"SAMPLE"),"alias")),fixed=TRUE))
    bind_rows(lapply(xml_find_all(p,".//RUN"),function(r) {
      f <- xml_find_all(r,".//SRAFile[@semantic_name='SRA Normalized']")
      raw <- xml_find_all(r,".//SRAFile[@supertype='Original']")
      stopifnot(length(f)==1L,length(raw)==2L)
      row <- data.frame(experiment,run=xml_attr(r,"accession"),spots=as.numeric(xml_attr(r,"total_spots")),
        bases=as.numeric(xml_attr(r,"total_bases")),archive=xml_attr(f,"url"),
        bytes=as.numeric(xml_attr(f,"size")),md5=xml_attr(f,"md5"),xml=file_sha(path),
        xml_url=address,original_files=length(raw))
      for (mate in 1:2) for (key in c("filename","url","size","md5"))
        row[[paste0(key,mate)]] <- xml_attr(raw[[mate]],key)
      row
    }))
  }))
}
sequencing <- left_join(samples,bind_rows(parse_runs(0),parse_runs(1)),by="experiment",relationship="one-to-many")
stopifnot(!anyNA(sequencing$run),!anyDuplicated(sequencing$run),nrow(sequencing)==16L)
write_precise(sequencing,file.path(tables,"gu_sequencing.tsv"))

# 3. ENA compressed sizes and hashes describe the files actually
# selected for read ranges. Assert 151 bases per mate per spot.
ena <- read.delim(file.path(archive,"ena.tsv"))
linked <- left_join(sequencing,ena,by=c(run="run_accession"),relationship="one-to-one")
stopifnot(all(linked$sample_alias==linked$gsm),all(linked$experiment_accession==linked$experiment),
    all(linked$spots==linked$read_count),all(linked$bases==linked$base_count),
    all(linked$bases==302*linked$spots))
mates <- bind_rows(lapply(seq_len(nrow(linked)),function(i) {
  lib <- linked[i, ]
  split_field <- function(k) strsplit(lib[[k]],";",fixed=TRUE)[[1]]
  paths <- split_field("fastq_ftp")
  size <- as.numeric(split_field("fastq_bytes"))
  md5 <- split_field("fastq_md5")
  stopifnot(length(paths)==2L,length(size)==2L,length(md5)==2L,
            all(startsWith(paths,"ftp.sra.ebi.ac.uk/")),
            all(endsWith(paths,paste0("/",lib$run,"_",1:2,".fastq.gz"))))
  data.frame(lib[rep(1,2),c("gsm","run","material","genotype","rep","spots")],
             mate=1:2,url=paste0("https://",paths),size,md5,row.names=NULL)
}))
write_precise(mates,file.path(tables,"gu_ena.tsv"))
print(mates %>% group_by(material,mate) %>% summarise(files=n(),GB=sum(size)/1e9,.groups="drop"))

# 4. The archived manuscript names a different supplementary file.
# The actual assay controls are in the publisher's third supplement.
doc <- read_xml(file.path(work,"downloads/literature/PMC9295050.xml"))
media <- xml_find_all(doc,".//media")
print(xml_attrs(media))
controls <- data.frame(article="https://www.nature.com/articles/s41588-022-01063-6",
  url=paste0("https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01063-6/MediaObjects/",sheet),
  file=sheet,sha256=file_sha(file.path(archive,sheet)))
print(readxl::excel_sheets(file.path(archive,sheet)))
write_precise(controls,file.path(tables,"gu_control_file.tsv"))
cat("Saved",nrow(samples),"sample identities and",nrow(mates),"mate records in",tables,"\n")
