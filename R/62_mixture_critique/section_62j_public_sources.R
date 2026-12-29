# 62_mixture_critique/section_62j_public_sources.R
# Which developing cerebellar samples provide total modified CG independently of the adult atlas?
# Unit    An ENA run, GEO sample or normalized public track.
# Inputs  Retained ENA responses and GEO text, granule SRA XML and UCSC track-list response.
# Outputs 62_mixture_critique/tables/{ena_*,laas_runs,laas_tracks,methbase_tracks}.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62j_public_sources.R

source("62_mixture_critique/dna_inputs.R")
archive <- file.path(work,"scratch/mixture_critique")
tracks <- file.path(work,"retained/mixture_critique")
details <- file.path(work,"downloads/granule_dna/ena.tsv")
experiments_xml <- file.path(work,"downloads/granule_dna/sra.xml")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- paste0("GSM",9705183:9705186)
study <- "PRJNA1459361"

# 1. Reconstruct the two public search expressions. The returned snapshots
# preserve their original run order. No retrieval is required on this pass.
fields <- c("study_title","sample_title","experiment_title","tissue_type","sample_description")
terms <- c("cerebell","granule","medulloblas")
matches <- unlist(lapply(fields,function(f) paste0(f,'="*',terms,'*"')))
strategies <- c(bisulfite='library_strategy="Bisulfite-Seq"',
  other=paste0('(library_strategy="OTHER" OR library_strategy="WGS") AND ',
    '(study_title="*methyla*" OR study_title="*methylom*" OR experiment_title="*methyla*" OR experiment_title="*methylom*")'))
queries <- data.frame(key=names(strategies),query=paste0("tax_tree(10090) AND ",strategies," AND (",
  paste(matches,collapse=" OR "),")"),fields=paste(c("study_accession","run_accession","study_title","sample_title",
  "experiment_title","tissue_type","library_strategy","first_public"),collapse=","))
encode <- function(x) gsub("%20","+",utils::URLencode(x,reserved=TRUE),fixed=TRUE)
queries$url <- paste0("https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=",
  vapply(queries$query,encode,""),"&fields=",encode(queries$fields[1]),"&limit=0&format=tsv")
write_precise(queries,file.path(out,"ena_queries.tsv"))
search <- list()
for (key in names(strategies)) {
  d <- read.delim(file.path(archive,paste0(key,".tsv")),quote="",check.names=FALSE)
  stopifnot(setequal(names(d),strsplit(queries$fields[1],",",fixed=TRUE)[[1]]))
  search[[key]] <- d
  labels <- c("study_accession","study_title","library_strategy")
  groups <- do.call(paste,c(d[labels],sep="|"))
  index <- do.call(rbind,lapply(split(d,groups),function(block)
    data.frame(block[1,labels],n=nrow(block),example=block$run_accession[1],
               released=min(block$first_public),row.names=NULL)))
  index <- index[do.call(order,c(index[labels],method="radix")),]
  cat(key,nrow(d),"runs across",nrow(index),"study/strategy pairs\n")
  write_precise(index,file.path(out,paste0("ena_",key,".tsv")))
}

# 2. A processed track labeled 5hmC is derived by subtraction. Separate
# the bisulfite-only libraries from their oxidation counterparts using
# the actual treatment field in each GEO record.
geo_record <- function(id) {
  file <- file.path(archive,paste0(id,".txt"))
  lines <- readLines(file,warn=FALSE)
  value <- function(key) {
    line <- lines[grepl(key,lines,fixed=TRUE)]
    if (length(line)!=1L) stop(id," expected one record for ",key)
    sub("^[^=]+ = ","",line)
  }
  stopifnot(value("!Sample_geo_accession")==id,startsWith(value("!Sample_status"),"Public"),
            value("Assembly:")=="Assembly: mm10")
  title <- value("!Sample_title")
  treatment <- sub("^treatment: ","",value("treatment:"))
  experiment <- sub(".*term=","",value("SRA:"))
  link <- sub("^ftp:","https:",value("CpG.bw"))
  stopifnot(startsWith(link,paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9705nnn/",id,"/suppl/",id,"_")))
  path <- file.path(tracks,basename(link))
  bw <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(bw$close())
  stopifnot(reticulate::py_to_r(bw$isBigWig()),reticulate::py_to_r(bw$chroms("chr1"))==195471971L)
  data.frame(sample=id,metadata=paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=",id,
    "&targ=self&form=text&view=full"),metadata_sha256=sha(file),title=title,treatment=treatment,
    experiment_accession=experiment,link=link,track=basename(link),bytes=file.size(path),sha256=sha(path))
}
geo <- do.call(rbind,lapply(samples,geo_record))
stopifnot(identical(geo$treatment,rep(c("bisulfite-only","oxidation+bisulfite"),2L)))
print(geo[c("sample","title","treatment","experiment_accession")])
write_precise(geo,file.path(out,"laas_tracks.tsv"))

# 3. Rebuild the join on the eight ENA run records and four distinct
# experiment accessions. The search snapshot identifies all eight runs.
# The companion granule study preserved an independent ENA response
# containing both FASTQ URLs, byte lengths and MD5s for each run.
# Establish the paired layout from the matching normalized SRA records.
files <- read.delim(details,check.names=FALSE,na.strings=c("NA",""))
discovery <- subset(search$bisulfite,study_accession==study)
stopifnot(!anyDuplicated(discovery$run_accession),!anyDuplicated(files$run_accession),
          setequal(discovery$run_accession,files$run_accession))
packages <- xml2::xml_find_all(xml2::read_xml(experiments_xml),"//EXPERIMENT_PACKAGE")
read_layout <- function(package) {
  experiment <- xml2::xml_find_first(package,"./EXPERIMENT")
  run <- xml2::xml_find_all(package,".//RUN")
  entry <- xml2::xml_find_all(experiment,"./DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_LAYOUT/*")
  stopifnot(length(entry)==1L)
  data.frame(run_accession=xml2::xml_attr(run,"accession"),
     experiment_accession=xml2::xml_attr(experiment,"accession"),
     library_layout=xml2::xml_name(entry),spots=as.numeric(xml2::xml_attr(run,"total_spots")),
     bases=as.numeric(xml2::xml_attr(run,"total_bases")))
}
# Run-specific SRA queries can return the same pair of lanes twice.
layout <- unique(do.call(rbind,lapply(packages,read_layout)))
stopifnot(!anyDuplicated(layout$run_accession),all(layout$library_layout=="PAIRED"),
          setequal(layout$run_accession,files$run_accession))
layout <- layout[match(discovery$run_accession,layout$run_accession),]
files <- files[match(discovery$run_accession,files$run_accession),]
stopifnot(all(layout$experiment_accession==files$experiment_accession),
          all(layout$bases==files$base_count),all(layout$spots==files$read_count))
for (key in c("fastq_bytes","fastq_ftp","fastq_md5")) {
  stopifnot(all(lengths(strsplit(files[[key]],";",fixed=TRUE))==2L))
}
# ENA did not report an SRA byte length in the original release. Its
# absent field stays missing. SRA's own normalized object size in 69gd01
# describes a separate archive resource.
read_info <- data.frame(library_layout=layout$library_layout,
    files[c("base_count","read_count","fastq_bytes","fastq_ftp","fastq_md5")],
    sra_bytes=NA_real_)
accession <- sub(".*(GSM[0-9]+):.*","\\1",discovery$experiment_title)
assignment <- match(accession,geo$sample)
unmatched <- discovery[is.na(assignment),]
stopifnot(!nrow(unmatched),all(geo$title[assignment]==discovery$sample_title),
          all(geo$experiment_accession[assignment]==files$experiment_accession),
          all(geo$sample[assignment]==files$sample_alias))
combined <- data.frame(geo[assignment,c("sample","title","treatment","experiment_accession")],
  discovery[c("run_accession","study_accession","sample_title","first_public")],read_info,row.names=NULL)
combined <- combined[order(combined$run_accession),]
print(combined[c("sample","run_accession","base_count","read_count")])
write_precise(combined,file.path(out,"laas_runs.tsv"))

# 4. Match the two bisulfite-only accessions to the independent mm39
# coverage and methylation tracks with the same experiment IDs.
experiments <- geo$experiment_accession[geo$treatment=="bisulfite-only"]
hub <- jsonlite::read_json(file.path(archive,"tracklist.json"),simplifyVector=FALSE)
container <- hub$mm39$SRP696030
metadata <- list()
for (section in container) {
  if (!is.list(section)) next
  for (key in names(section)) {
    record <- section[[key]]
    if (!is.list(record) || !startsWith(record$type,"bigWig")) next
    labels <- strsplit(key,"_",fixed=TRUE)[[1]]
    if (!labels[2] %in% experiments) next
    metadata[[key]] <- data.frame(track=key,kind=labels[3],experiment=labels[2],
                                 url=record$bigDataUrl,label=record$longLabel)
  }
}
methbase <- do.call(rbind,metadata)
methbase <- methbase[order(methbase$track,method="radix"),]
stopifnot(nrow(methbase)==4L,all(table(methbase$experiment,methbase$kind)==1L))
write_precise(methbase,file.path(out,"methbase_tracks.tsv"))
cat("Saved the public sample and track crosswalk to",out,"\n")
