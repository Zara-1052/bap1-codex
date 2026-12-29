# 29_raw/section_29u01_adult_sources.R
# Which deposited read pairs correspond to the eight adult H3K27me3 libraries?
# Unit    an ENA run, linked BioSample and its two submitted FASTQ files
# Inputs  retained PRJNA1418631 study XML and ENA records, and 20a public sample labels
# Outputs 29_raw/tables/adult_sources/ exact public roster, accession queries and assembly fingerprints
# From research/R in mariner_env run
# Rscript 29_raw/section_29u01_adult_sources.R

library(data.table)
library(xml2)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_raw/tables/adult_sources"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source_folder <- "../investigations/polycomb/results"
study <- fread("../investigations/rna/tables/public_bioproject_ena.tsv",colClasses="character")
selected <- study[grepl("H3K27me3_late",experiment_title)]
index <- Sys.getenv("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
mariner <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/mariner_env")
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character",na.strings="NA")

# 29u01.1  Rebuild the exact accession sets without any new transfer ----
# The ENA and NCBI files are records from the same project. Their
# identifiers, paired spot counts and read lengths must agree.
paths <- file.path(source_folder,c("sra_me3.xml","biosample_me3.xml","ena_read_run.tsv"))
ids <- list(sra=selected$run_accession,biosample=selected$sample_accession)
requests <- vapply(names(ids),function(db) paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=",
             db,"&id=",paste(sort(ids[[db]],method="radix"),collapse=","),"&retmode=xml"),"")
ena <- fread(paths[3L],integer64="double")
requests <- c(requests,paste0("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1418631",
                   "&result=read_run&fields=",paste(names(ena),collapse=","),"&format=tsv"))
write_precise(data.table(file=basename(paths),request=requests,bytes=file.size(paths),
                    sha256=fingerprint(paths)),file.path(out,"metadata_inputs.tsv"))
roster <- ena[grepl("H3K27me3_late",experiment_title)]
runs <- xml_find_all(read_xml(paths[1L]),".//RUN")
samples <- xml_find_all(read_xml(paths[2L]),".//BioSample")
stopifnot(nrow(roster)==8L,uniqueN(roster$run_accession)==8L,uniqueN(roster$sample_accession)==8L,
          setequal(roster$run_accession,ids$sra),setequal(roster$sample_accession,ids$biosample))

# 29u01.2  Distinguish original submissions from normalized read copies ----
# The first processing route used the uploaded R1 and R2 files.
# Check the filenames and source against both the run and BioSample
# before deriving the condition and within-condition number.
registration <- function(i) {
  row <- roster[i]
  run <- runs[xml_attr(runs,"accession")==row$run_accession]
  bio <- samples[xml_attr(samples,"accession")==row$sample_accession]
  stopifnot(length(run)==1L,length(bio)==1L,xml_attr(bio,"access")=="public")
  fields <- xml_find_all(bio,"./Attributes/Attribute")
  attrs <- setNames(xml_text(fields),xml_attr(fields,"attribute_name"))
  label <- xml_text(xml_find_first(bio,"./Ids/Id[@db_label='Sample name']"))
  condition <- if (endsWith(row$experiment_title,"control")) "ctrl" else "mut"
  replicate <- as.integer(substr(label,nchar(label),nchar(label)))
  stopifnot(label==paste0("H3K27me3Late",if (condition=="ctrl") "Ctrl" else "Mut",replicate),
        as.numeric(xml_attr(run,"total_spots"))==row$read_count,
        as.numeric(xml_attr(run,"total_bases"))==row$base_count)
  original <- xml_find_all(run,".//SRAFile[@supertype='Original']")
  original <- original[order(xml_attr(original,"filename"))]
  stopifnot(length(original)==2L,all(xml_attr(original,"filename")==paste0(label,"R",1:2,".fastq.gz")),
         all(startsWith(xml_attr(original,"url"),paste0("https://sra-pub-src-1.s3.amazonaws.com/",row$run_accession,"/"))))
  result <- data.table(accession=row$run_accession,biosample=row$sample_accession,label=label,condition=condition,
                       rep=replicate,reads=row$read_count,bases=row$base_count)
  for (field in c("tissue","age","sex","collection_date","birth_date","strain"))
    result[,(field):=attrs[[field]]]
  for (j in 1:2) {
    for (field in c("url","size","md5")) result[,(paste0(field,j)):=xml_attr(original[j],field)]
  }
  result
}
libraries <- rbindlist(lapply(seq_len(nrow(roster)),registration))[order(rep,condition)]
check <- public[match(libraries$accession,run_accession)]
stopifnot(identical(libraries$label,check$public_name),identical(libraries$biosample,check$sample_accession),
      all(libraries$sex=="male" & libraries$tissue=="cerebellum"),
      all(libraries$condition==rep(c("ctrl","mut"),4L)),all(libraries$rep==rep(1:4,each=2L)),
      all(libraries[,uniqueN(collection_date),by=rep]$V1==1L))
for (field in c("size1","size2","md51","md52","url1","url2")) stopifnot(identical(libraries[[field]],check[[field]]))
print(libraries[,.(accession,biosample,label,age,sex,collection_date,reads)])
write_precise(libraries,file.path(out,"public_me3.tsv"))

# 29u01.3  Identify the genome index and original executable versions ----
# These are the six components of the hard-masked mm10 alignment.
# Later alternate processing used a different index at the same build.
assembly <- sort(Sys.glob(paste0(index,".*.bt2")))
stopifnot(length(assembly)==6L)
tools <- file.path(mariner,"bin",c("fastp","bowtie2"))
for (executable in tools) print(system2(executable,"--version",stdout=TRUE,stderr=TRUE)[1L])
files <- c(assembly,tools)
write_precise(data.table(path=files,size=file.size(files),sha256=fingerprint(files)),file.path(out,"software.tsv"))
cat("Saved",nrow(libraries),"paired-source records under",out,"\n")
