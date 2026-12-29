# 29_reference/section_29f01_public_sources.R
# Which public measurements describe the normal developmental trajectory?
# Unit    a GEO sample and its antibody, age, role and input assignment
# Inputs  retained normal development SOFT records, Ramesh supplements, TRAP counts and the four available Laas BigWigs
# Outputs 29_reference/tables/ source receipts, public track catalogs and matched IP/input pairs
# From research/R in mariner_env run
# Rscript 29_reference/section_29f01_public_sources.R

library(data.table)
setDTthreads(1L)
source("29_reference/chip_sources.R")
out <- public_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)

# 29f01.1  Identify every retained acquisition by release and digest ----
# These are the original public URLs for provenance. This step reads
# the in-place copies. The largest missing sources have derived tiles.
soft <- c(list.files(source_dir,pattern="^GSE[0-9]+_(self|gsm)[.]txt$",full.names=TRUE),
          list.files(series_dir,pattern="^GSE[0-9]+_(self|gsm)[.]txt$",full.names=TRUE))
workbooks <- file.path(source_dir,paste0("elife-86273-supp",2:3,".xlsx"))
trap <- file.path(series_dir,"GSE223486_RNAseq_counts.csv.gz")
sources <- c(soft,workbooks,trap)
geo_url <- function(path) {
  id <- sub("_.*","",basename(path))
  target <- sub(".*_([a-z]+)[.]txt$","\\1",basename(path))
  paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=",id,"&targ=",target,"&form=text&view=full")
}
urls <- c(geo_url(soft),paste0("https://pmc-oa-opendata.s3.amazonaws.com/PMC10181825.1/",basename(workbooks)),
          paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223486/suppl/",basename(trap)))
receipts <- data.table(file=basename(sources),path=sources,url=urls,bytes=file.size(sources),sha256=fingerprint(sources))
stopifnot(!anyDuplicated(receipts$file))
print(receipts[,.(file,bytes)])
write_precise(receipts,file.path(out,"source_files.tsv"))
preview <- readLines(gzfile(trap),n=3)
cat(substr(preview,1L,410L),sep="\n")

# 29f01.2  Mätlik H3K27me3 IPs have a small set of shared inputs ----
# Require the declared mm10 cerebellum source and find each IP by
# accession. The first two replicates at each age share one input.
matlik <- geo_samples(file.path(source_dir,"GSE223485_gsm.txt"))
normal_me3 <- function(record) {
  gsm <- sub("^\\^SAMPLE = ","",record[1L])
  title <- field(record,"title")
  if (!grepl("H3K27me3",title)) return(NULL)
  age <- sub(",.*","",title)
  role <- if (grepl("Input",title)) "input" else "IP"
  rep <- regmatches(title,gregexpr("rep[0-9]+",title))[[1L]]
  reps <- paste(sub("rep","",rep),collapse=",")
  uri <- field(record,"supplementary_file_2")
  stopifnot(any(grepl("Assembly: mm10",record)),any(grepl("cerebellum",record)),
    startsWith(uri,"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/"),endsWith(uri,".bw"),grepl(gsm,uri),
    age %in% c("P7","P12","P21"),length(rep)>0L,grepl(paste0("_",age,"_"),uri),
    (role=="input")==grepl("_input_",uri))
  data.table(gsm,title,age,role,reps,url=sub("^ftp:","https:",uri))
}
profiles <- rbindlist(lapply(matlik,normal_me3))
stopifnot(!anyDuplicated(profiles$gsm))
inputs <- profiles[role=="input"]
ip <- profiles[role=="IP"]
pairs <- rbindlist(lapply(seq_len(nrow(ip)),function(i) {
  match <- ip$age[i]==inputs$age & vapply(strsplit(inputs$reps,",",fixed=TRUE),
                                function(s) ip$reps[i] %in% s,TRUE)
  if (sum(match)!=1L) stop("Ambiguous input for ",ip$gsm[i])
  data.table(ip=ip$gsm[i],input_gsm=inputs$gsm[match],stage=ip$age[i],rep=ip$reps[i])
}))
print(pairs)
write_precise(profiles,file.path(out,"matlik_manifest.tsv"))
write_precise(pairs,file.path(out,"matlik_pairs.tsv"))

# 29f01.3  Laas provides one deposited IP per age and mark ----
# The cell label changes from progenitor at P7 to granule cell at
# P21. Do not interpret deposition as replicated animal observations.
laas <- geo_samples(file.path(series_dir,"GSE329815_gsm.txt"))
normal_marks <- function(record) {
  if (!"!Sample_series_id = GSE330241" %in% record) return(NULL)
  title <- field(record,"title")
  if (!grepl("^(GC|GCP), P(7|21), (input for )?H3K",title)) return(NULL)
  gsm <- sub("^\\^SAMPLE = ","",record[1L])
  parts <- strsplit(title,", ",fixed=TRUE)[[1L]]
  cell <- parts[1L]
  age <- parts[2L]
  role <- if (startsWith(parts[3L],"input")) "input" else "IP"
  mark <- sub("^input for ","",parts[3L])
  antibody <- sub(".*antibody: ","",grep("^!Sample_characteristics_ch1 = antibody:",record,value=TRUE))
  files <- grep("^!Sample_supplementary_file.*[.]bw$",record,value=TRUE)
  url <- sub("^ftp:","https:",sub("^.* = ","",files))
  stopifnot(length(antibody)==1L,(role=="input")== (antibody=="input"),
       role=="input" || startsWith(antibody,paste0(mark," (")),
       mark %in% c("H3K36me3","H3K36me2","H3K9me3","H3K27ac"),(age=="P7")== (cell=="GCP"),
       any(grepl("Assembly: mm10",record)),any(grepl("Cerebellum",record)),any(grepl("C57Bl/6J",record)),
       length(url)==1L,endsWith(url,paste0(paste(gsm,age,cell,mark,role,sep="_"),".bw")))
  data.table(gsm,title,age,role,mark,cell,antibody,url,reps="single_GSM")
}
sources <- rbindlist(lapply(laas,normal_marks))
setorder(sources,-mark,age,role)
stopifnot(!anyDuplicated(sources$gsm),!anyDuplicated(sources,by=c("age","role","mark")))
print(sources[,.(gsm,cell,age,role,antibody)])
write_precise(sources,file.path(out,"laas_manifest.tsv"))
retained <- sources[mark=="H3K27ac"]
retained[,path:=file.path(study,"laas_bw",paste0(gsm,".bw"))]
retained[,c("sha256","bytes"):=list(fingerprint(path),file.size(path))]
write_precise(retained,file.path(out,"laas_original_files.tsv"))
cat("Saved source identities for",nrow(profiles)+nrow(sources),"ChIP and input tracks in",out,"\n")
