# 54_enzyme_controls/section_54e02_endpoint_calls.R
# Which genomic strands carry WGBS and ACE signals after TET3 induction?
# Unit: a single deposited Bismark call within each of twelve sample libraries.
# Inputs: retained endpoint archives and manifest, complete mm10 and Table S1.
# Outputs: tables/counts/{counts,qc,totals}.tsv and tables/boundary.tsv.
# Working directory: research/R
# Rscript 54_enzyme_controls/section_54e02_endpoint_calls.R

source("54_enzyme_controls/enzyme_inputs.R")
source("54_enzyme_controls/endpoint_motifs.R")
source("69_strand_index/converted_words.R")
folder <- file.path(enzyme_tables,"counts")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
path <- file.path(source_data,"geo")
manifest <- read.delim(file.path(study,"endpoints.tsv"))
fasta <- file.path(control_work,"reference_data/mm10_full/mm10.fa")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Verify the local release. Table S1 supplies protected,
# unprotected and total counts before genomic filtering.
files <- file.path(path,manifest$name)
stopifnot(all(file.size(files)==manifest$bytes),all(vapply(files,sha,"")==manifest$sha256))
samples <- manifest[manifest$assay!="reference",]
archive <- file.path(path,"s1_s2.zip")
stopifnot(sha(archive)=="4dab9fe02209e7d3472baac5aea12cb96915c4a8517474f8942c1cfa6f5b33a4")
sheet <- unzip(archive,files="sciadv.abm2427_data_file_s1.xlsx",exdir=tempdir())
s1 <- as.data.frame(readxl::read_excel(sheet,sheet="Sheet1",col_names=FALSE,col_types="text"))
titles <- sub("[.]txt[.]gz$","",sub("^GSM[0-9]+_","",samples$name))
rows <- match(titles,s1[[1]])
stopifnot(!anyNA(rows))
expected <- sapply(s1[rows,9:11],as.numeric)
print(data.frame(sample=samples$gsm,expected))

# 2. Keep all reference contigs. Convert UCSC names to the
# deposited Bismark aliases, including mitochondria and scaffolds.
index <- read.delim(paste0(fasta,".fai"),header=FALSE)
aliases <- sub("^chr","",index$V1)
aliases[aliases=="M"] <- "MT"
aliases <- sub("^([0-9XY]+|Un)_((GL|JH)[0-9]+)(_random)?$","\\2.1",aliases)
bed <- read.delim(file.path(path,"CpG_Il_mm10.bed"),header=FALSE,
                  col.names=c("chrom","start","end"),colClasses=c("character","integer","integer"))
stopifnot(!anyDuplicated(aliases),all(bed$chrom %in% aliases),all(bed$end>bed$start))
islands <- lapply(split(bed,bed$chrom),function(x) list(start=sort(x$start),end=sort(x$end)))
stopifnot(sha(fasta)=="77b2ba3a7d3e35dd1f3d01332c3994f36744ffef8ce285bda0f4a11b5972b70d")
genome <- setNames(lapply(index$V1,function(chr) read_mm10_bytes(fasta,chr)),aliases)
scopes <- c("all","base_nonCGI","expanded_nonCGI","dyad_nonCGI")

# 3. Count a protected call for Z. Let the reference determine the
# physical strand and hexamer. Keep the two end times and their
# three replicates separate. Retain missing-context diagnostics.
measure_sample <- function(i) {
  sample <- samples[i,]
  file <- file.path(path,sample$name)
  con <- gzfile(file,"rt")
  header <- readLines(con,n=1L)
  close(con)
  stopifnot(header=="Bismark methylation extractor version v0.22.3")
  calls <- data.table::fread(file,skip=1L,header=FALSE,sep="\t",select=2:5,
            colClasses=list(character=c(2L,3L,5L),integer=4L),data.table=FALSE)
  names(calls) <- c("flag","chrom","base","call")
  stopifnot(all(calls$call %in% c("Z","z")),all(calls$flag %in% c("+","-")),
       all((calls$call=="Z")==(calls$flag=="+")))
  protected <- sum(calls$call=="Z")
  stopifnot(all(c(protected,nrow(calls)-protected,nrow(calls))==expected[i,]))
  by_chr <- split(seq_len(nrow(calls)),calls$chrom)
  result <- lapply(names(by_chr),function(chr)
      classify_calls(calls[by_chr[[chr]],],chr,genome[[chr]],islands[[chr]]))
  amount <- Reduce("+",lapply(result,"[[","counts"))
  stopifnot(sum(amount[,,1,1])>=.95*nrow(calls))
  key <- sample[c("assay","hour","rep","gsm")]
  tags <- expand.grid(hexamer=hexamers,strand=c("+","-"),scope=scopes,stringsAsFactors=FALSE)
  counts <- data.frame(key[rep(1,nrow(tags)),],tags,protected=c(amount[,,,2]),calls=c(amount[,,,1]),row.names=NULL)
  qc <- dplyr::bind_rows(lapply(result,"[[","qc"))
  qc$gsm <- sample$gsm
  edge <- dplyr::bind_rows(lapply(result,"[[","boundary"))
  if (nrow(edge)) edge$gsm <- sample$gsm
  cat(sample$gsm,nrow(calls),"calls,",sum(qc$non_cg),"non-CG coordinates\n")
  list(counts=counts,qc=qc,totals=data.frame(key,protected,calls=nrow(calls),matches_S1=TRUE),
       boundary=if (sample$assay=="WGBS") edge else NULL)
}
result <- parallel::mclapply(seq_len(nrow(samples)),measure_sample,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(samples$gsm[bad[1]]," ",result[[bad[1]]])
for (name in c("counts","qc","totals")) {
  y <- dplyr::bind_rows(lapply(result,"[[",name))
  write_precise(y,file.path(folder,paste0(name,".tsv")))
}
boundary <- dplyr::bind_rows(lapply(result,"[[","boundary"))
print(boundary)
write_precise(boundary,file.path(enzyme_tables,"boundary.tsv"))
cat("Saved",length(result),"libraries and",nrow(boundary),"additional edge exclusions in",enzyme_tables,"\n")
