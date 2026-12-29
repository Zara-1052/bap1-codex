# 46_ring_dna/section_46e_public_libraries.R
# Which normal and Dnmt3a-perturbed cortical libraries can we compare?
# Unit: a deposited GEO accession and its biological source.
# Inputs: GSE164265, GSE141587 and GSE199885 SOFT, six Li supplements,
# local GEO track files under work/downloads/ring_dna.
# Outputs: 46_ring_dna/tables/{external_files,gu_checks,li_checks,
# li_methylc_sources,li_regions_bed}.tsv
# Working directory: research/R
# Rscript 46_ring_dna/section_46e_public_libraries.R

source("shared/geo_records.R")
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/ring_dna")
tables <- "46_ring_dna/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
gu_ids <- c(5683981:5683988,5683973,5683974,5005395,5005396,5683978,5683977,5683976,5683975)
chip_ids <- 4209246:4209249
p39 <- 6346236:6346239
p0 <- 5050891:5050898
earlier <- 4209238:4209241
supplements <- paste0("elife-66909-supp",c(1,3,6,7,9,10),".xlsx")
series <- c("GSE141587","GSE164265","GSE199885")
data.table::setDTthreads(2L)
save_table <- function(x,name) data.table::fwrite(x,file.path(tables,paste0(name,".tsv")),sep="\t",na="NA")

# 1. The local files preserve the source releases. Keep hashes to detect
# changes in a workbook or GEO entry even if the filename remains the same.
files <- c(supplements,paste0(series,".soft"))
paths <- file.path(folder,files)
urls <- c(paste0("https://pmc-oa-opendata.s3.amazonaws.com/PMC9170249.1/",supplements),
          paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=",series,"&targ=all&form=text&view=full"))
inputs <- data.frame(url=urls,file=files,size=file.size(paths),sha256=vapply(paths,file_sha,""))
save_table(inputs,"external_files")
for (file in supplements) {
  sheets <- readxl::excel_sheets(file.path(folder,file))
  cat(file,paste(sheets,collapse=", "),"\n")
}
records <- setNames(lapply(series,function(id) geo_samples(file.path(folder,paste0(id,".soft")))),series)
print(lengths(records))

# 2. Attach tissue, assembly and file from the record for that accession.
# A Gu methylation column is one library. The other Gu records are tracks.
describe <- function(series,ids) {
  rows <- lapply(paste0("GSM",ids),function(gsm) {
    info <- records[[series]][[gsm]]
    url <- sub("^ftp:","https:",geo_field(info,"supplementary_file_1"))
    build <- geo_values(info,"data_processing")
    genome <- sub("^Genome_build: ","",build[startsWith(build,"Genome_build: ")])
    stopifnot(length(genome)==1L,genome==if (series=="GSE164265") "mm9" else "mm10",
              startsWith(basename(url),gsm))
    data.frame(gsm,series,file=basename(url),title=geo_field(info,"title"),
               sample=paste(geo_values(info,"characteristics_ch1"),collapse=" | "),assembly=genome,url)
  })
  do.call(rbind,rows)
}
local_tracks <- function(x) {
  path <- file.path(folder,"geo",x$file)
  x$size <- file.size(path)
  x$sha256 <- vapply(path,file_sha,"")
  print(x[c("gsm","title","assembly","size")])
  x
}
gu <- local_tracks(describe("GSE164265",gu_ids))
li <- local_tracks(describe("GSE141587",chip_ids))
save_table(gu,"gu_checks")
save_table(li,"li_checks")

# 3. The early P39 records are marked as superseded. For the published
# samples check biological pooling and raw read counts against supplement 1.
methyl <- describe("GSE141587",c(p39,p0,earlier))
metrics <- as.data.frame(readxl::read_excel(file.path(folder,supplements[1]),sheet="MethylC-seq"))
methyl$instrument <- vapply(methyl$gsm,function(id)
  geo_field(records$GSE141587[[id]],"instrument_model"),"")
methyl$note <- vapply(methyl$gsm,function(id)
  paste(geo_values(records$GSE141587[[id]],"description"),collapse=" | "),"")
methyl$published <- !grepl("not used in the manuscript",methyl$note,fixed=TRUE)
stopifnot(setequal(methyl$gsm[!methyl$published],paste0("GSM",earlier)))
for (id in methyl$gsm) {
  text <- records$GSE141587[[id]]
  stopifnot(any(grepl("1-based",text,fixed=TRUE)),any(grepl("allc",text,ignore.case=TRUE)))
}
key <- sub("^MethylC-seq_","",methyl$title)
j <- match(key,metrics[[1]])
methyl$pooled <- ifelse(methyl$published,as.numeric(metrics[[2]][j]),NA)
methyl$raw_reads <- ifelse(methyl$published,as.numeric(metrics[[3]][j]),NA)
stopifnot(all(methyl$instrument[methyl$published]=="Illumina NovaSeq 6000"),
          all(methyl$pooled[methyl$gsm %in% paste0("GSM",p39)]==2),
          all(methyl$pooled[methyl$gsm %in% paste0("GSM",p0)]==1),
          all(grepl("excitatory pyramidal neurons",methyl$sample[methyl$published])))
print(methyl[c("gsm","title","published","pooled","raw_reads")])
save_table(methyl,"li_methylc_sources")

# 4. Preserve the published BED coordinates separately from the workbook.
# The end convention will be tested against the base measurements.
text <- readLines(file.path(folder,"GSE141587.soft"),warn=FALSE)
links <- sub("^!Series_supplementary_file = ftp:","https:",text[startsWith(text,"!Series_supplementary_file = ")])
use <- links[grepl("supplementary_files_README|MethylCseq_|ChIPseq_differential_H3K27me3_P39_",links)]
paths <- file.path(folder,basename(use))
stopifnot(length(use)==9L,all(file.exists(paths)))
save_table(data.frame(url=use,file=basename(paths),size=file.size(paths),sha256=vapply(paths,file_sha,"")),
           "li_regions_bed")
cat("Saved public file identities and biological groups in",tables,"\n")
