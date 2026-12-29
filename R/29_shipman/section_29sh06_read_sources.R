# 29_shipman/section_29sh06_read_sources.R
# Is there residual H3K27me3-associated structure in the corresponding input DNA?
# Unit    a ChIP or input run in the quintuple-loss cell line
# Inputs  retained GSE243566 sample entries, SRA run XML and the earlier ENA size log
# Outputs six matched run identities, file roles and separate ENA and SRA records
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh06_read_sources.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
library(xml2)
geo <- geo_samples(file.path(series_dir,"GSE243566_gsm.txt"))
xml <- file.path(archive,"shipman_sra.xml")
logs <- "../investigations/polycomb/logs"
pattern <- "^C3H10T1-2_NSD123_SETD2_ASH1L_QuiKO_(input|H3K36me3)_rep([123])$"
target <- 1500000L

# 29sh06.1  Choose the six independent runs before reading the counts ----
# H3K36me2 and the other genotypes are excluded from this sampling
# experiment. The genome assembly, genotype and reagent annotations
# qualify each run independently of its paired-end mapping rate.
select_run <- function(z) {
  title <- field(z,"title")
  found <- regmatches(title,regexec(pattern,title))[[1L]]
  if (!length(found)) return(NULL)
  antibody <- if (found[2L]=="input") "chip antibody: none" else "H3K36me3 (Active Motif, 61101)"
  stopifnot(any(grepl(antibody,z,fixed=TRUE)),
       any(grepl("genotype: NSD1/2/3 SETD2 ASH1L quintuple knock-out",z,fixed=TRUE)),
       any(grepl("Assembly: mm10",z,fixed=TRUE)))
  biosample <- sub(".*/(SAMN[0-9]+).*","\\1",grep("^!Sample_relation = BioSample:",z,value=TRUE))
  experiment <- sub(".*term=(SRX[0-9]+).*","\\1",grep("^!Sample_relation = SRA:",z,value=TRUE))
  stopifnot(length(biosample)==1L,length(experiment)==1L)
  data.table(gsm=field(z,"geo_accession"),title,mark=found[2L],rep=as.integer(found[3L]),experiment,biosample)
}
selected <- rbindlist(lapply(geo,select_run))
setorder(selected,rep,-mark)
print(selected)
stopifnot(nrow(selected)==6L,!anyDuplicated(selected$gsm),!anyDuplicated(selected,by=c("mark","rep")))

# 29sh06.2  Distinguish original mate FASTQs from archive exports ----
# The XML reports spot and base totals as well as several alternative
# files, including the original and normalized forms. One paired spot
# contributes one observation to the random draw.
packages <- xml_find_all(read_xml(xml),".//EXPERIMENT_PACKAGE")
entries <- files <- list()
for (package in packages) {
  sample <- xml_find_first(package,"./SAMPLE")
  experiment <- xml_find_first(package,"./EXPERIMENT")
  run <- xml_find_all(package,".//RUN")
  stopifnot(length(run)==1L)
  accession <- xml_attr(run,"accession")
  library <- xml_find_first(experiment,"./DESIGN/LIBRARY_DESCRIPTOR")
  stopifnot(xml_text(xml_find_first(library,"./LIBRARY_STRATEGY"))=="ChIP-Seq",
            xml_text(xml_find_first(library,"./LIBRARY_SOURCE"))=="GENOMIC",
            length(xml_find_all(library,"./LIBRARY_LAYOUT/PAIRED"))==1L)
  id <- function(label) xml_text(xml_find_first(sample,paste0("./IDENTIFIERS/EXTERNAL_ID[@namespace='",label,"']")))
  entries[[accession]] <- data.table(experiment=xml_attr(experiment,"accession"),
        biosample=id("BioSample"),gsm=id("GEO"),accession,reads=as.integer(xml_attr(run,"total_spots")),
        bases=as.numeric(xml_attr(run,"total_bases")))
  raw <- xml_find_all(run,".//SRAFile")
  files[[accession]] <- data.table(accession,file=xml_attr(raw,"filename"),
      role=xml_attr(raw,"semantic_name"),type=xml_attr(raw,"supertype"),cluster=xml_attr(raw,"cluster"),
      source=xml_attr(raw,"url"),nbytes=as.numeric(xml_attr(raw,"size")),md5=xml_attr(raw,"md5"))
}
registration <- rbindlist(entries)
file_roles <- rbindlist(files)
key <- c("experiment","biosample","gsm")
record <- merge(selected,registration,by=key,sort=FALSE)
stopifnot(nrow(record)==6L,all(record$reads>target),!anyDuplicated(record$accession))
download <- file_roles[role=="SRA Normalized" & cluster=="public"]
stopifnot(all(download$file==download$accession),!anyDuplicated(download$accession))
record <- merge(record,download[,.(accession,source,nbytes,md5)],by="accession",sort=FALSE)
stopifnot(all(record$source==paste0("https://sra-pub-run-odp.s3.amazonaws.com/sra/",record$accession,"/",record$accession)))
print(record[,.(mark,rep,accession,reads,bases,nbytes)])
write_precise(record,file.path(out,"read_sources.tsv"))
write_precise(file_roles,file.path(out,"archive_files.tsv"))

# 29sh06.3  Recover the ENA route separately from its contemporaneous log ----
# ENA rewrote the original mate files. The recorded compressed sizes
# differ from the submitted FASTQ sizes. Avoid interpreting one archive's
# MD5 as proof of a file in another. Keep only observed ENA receipts.
log <- readLines(file.path(logs,"shipman_ena.log"),warn=FALSE)
line <- grep("^[^ ]+ GSM[0-9]+ C3H10T1-2_",log)
parts <- tstrsplit(log[line]," ",fixed=TRUE)
paired <- tstrsplit(parts[[7L]],";",fixed=TRUE)
ena <- data.table(gsm=parts[[2L]],title=parts[[3L]],accession=parts[[4L]],
       reads=as.integer(parts[[5L]]),bases=as.numeric(parts[[6L]]),
       size1=as.numeric(paired[[1L]]),size2=as.numeric(paired[[2L]]),
       metadata=tstrsplit(log[line-1L]," ",fixed=TRUE)[[2L]])
stopifnot(nrow(ena)==6L,nrow(ena[!record,on=c("gsm","title","accession","reads","bases")])==0L)
# These eight-digit SRR suffixes use 0 plus the final two digits
# for the subdirectory below the common SRR261 prefix.
stopifnot(all(nchar(ena$accession)==11L))
for (j in 1:2) {
  ena[,(paste0("url",j)):=paste0("https://ftp.sra.ebi.ac.uk/vol1/fastq/",substr(accession,1,6),
          "/",sprintf("%03d",as.integer(substring(accession,10L))),"/",accession,"/",accession,"_",j,".fastq.gz")]
}
receipts <- readLines(file.path(logs,"external_read_2.log"),warn=FALSE)
checks <- grep(" SRR[0-9]+_[12][.]fastq[.]gz [0-9]+ [a-f0-9]{32}$",receipts,value=TRUE)
evidence <- tstrsplit(checks," ",fixed=TRUE)
ena_digests <- data.table(filename=evidence[[2L]],bytes=as.numeric(evidence[[3L]]),md5=evidence[[4L]])
print(ena_digests)
write_precise(ena,file.path(out,"ena_sources.tsv"))
write_precise(ena_digests,file.path(out,"ena_hashes.tsv"))
cat("Saved SRA and ENA acquisition evidence in",out,"\n")
