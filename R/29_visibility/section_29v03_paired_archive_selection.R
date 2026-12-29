# 29_visibility/section_29v03_paired_archive_selection.R
# Which H3K27me3 profiles could be remapped in both indexes at fixed read depth?
# Unit    one submitted paired library and its one-based inclusive spot ranges
# Inputs  20a publication fields, downloaded SRA XML, 29u01 adult roster, 29r10 P12 roster, 27d sampling rule
# Outputs 29_visibility/tables/ mask_h3k27_libraries.tsv, mask_h3k27_sources.tsv, ranges.tsv and availability.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v03_paired_archive_selection.R

library(data.table)
library(xml2)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("27_esc/circular_spots.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
raw <- file.path(work,"downloads/bap1")
aligned <- file.path(work,"retained/polycomb/mask_pairs")
staged <- file.path(work,"scratch/polycomb/mask_pairs")
out <- "29_visibility/tables"
metadata <- "20_fragments/tables/public_metadata.tsv"
adult_file <- "29_raw/tables/adult_sources/public_me3.tsv"
early_file <- "29_raw/tables/precision/raw_early_samples.tsv"
archives <- sort(Sys.glob(file.path(raw,"sra_part*.xml")))
seed <- 64863L
strata <- 16L
size <- 125000L

# 29v03.1  Identify the submitted pairs independently of any alignment ----
public <- fread(metadata,integer64="double")[startsWith(xml_title,"H3K27me3_")]
stopifnot(nrow(public)==16L,!anyDuplicated(public$run_accession),
   all(public[,library_layout=="PAIRED" & study_accession=="PRJNA1418631" &
     tissue=="cerebellum" & grepl("CUT&RUN",comment,fixed=TRUE) & spots*202==bases]))
adult <- fread(adult_file)
early <- fread(early_file)
setnames(adult,"accession","run_accession")
fields <- c("run_accession","label","condition","rep","collection_date","age","sex")
samples <- rbind(adult[,..fields][,stage:="adult"],early[,..fields][,stage:="P12"])
omitted <- public[!samples,on="run_accession"]
if (nrow(omitted)) {print(omitted);stop("Missing run in the original sample definitions")}
public <- public[match(samples$run_accession,run_accession)]
stopifnot(nrow(samples)==16L,!anyDuplicated(samples$run_accession),all(samples$label==public$public_name),
    all(samples$condition==ifelse(endsWith(public$xml_title,"_control"),"ctrl","mut")),
    all(samples$rep==as.integer(sub(".*([0-9])$","\\1",samples$label))),
    all(public$sex==samples$sex),all(public$age==samples$age),
    all(public$collection_date==samples$collection_date))

# 29v03.2  Link the normalized SRA file used for this experiment ----
# The normalized object has a different checksum from the submitted
# read files, even when the two mate names and spot counts agree.
read_submission <- function(path) {
  records <- xml_find_all(read_xml(path),"./EXPERIMENT_PACKAGE")
  rbindlist(lapply(records,function(x) {
    run <- xml_find_all(x,"./RUN_SET/RUN")
    stopifnot(length(run)==1L)
    id <- xml_attr(run,"accession")
    r <- public[run_accession==id]
    if (!nrow(r)) return(NULL)
    submitted <- xml_find_all(run,".//SRAFile[@supertype='Original']")
    submitted <- submitted[order(xml_attr(submitted,"filename"))]
    file <- xml_find_all(run,".//SRAFile[@semantic_name='SRA Normalized']")
    stopifnot(length(file)==1L,xml_attr(file,"cluster")=="public",
       xml_attr(file,"url")==sprintf("https://sra-pub-run-odp.s3.amazonaws.com/sra/%s/%s",id,id),
       length(xml_find_all(x,"./EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_LAYOUT/PAIRED"))==1L,
       xml_text(xml_find_first(x,"./EXPERIMENT/TITLE"))==r$xml_title,
       xml_text(xml_find_first(x,"./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']"))==r$sample_accession,
       as.numeric(xml_attr(run,"total_spots"))==r$spots,as.numeric(xml_attr(run,"total_bases"))==r$bases,
       length(submitted)==2L,all(xml_attr(submitted,"filename")==paste0(r$public_name,"R",1:2,".fastq.gz")),
       all(xml_attr(submitted,"filename")==c(r$filename1,r$filename2)),
       all(xml_attr(submitted,"md5")==c(r$md51,r$md52)))
    data.table(run_accession=id,archive=xml_attr(file,"url"),md5=xml_attr(file,"md5"),
       size=as.numeric(xml_attr(file,"size")),source_xml=basename(path))
  }),fill=TRUE)
}
links <- rbindlist(lapply(archives,read_submission))
stopifnot(nrow(links)==nrow(samples),!anyDuplicated(links$md5),setequal(links$run_accession,samples$run_accession))
panel <- samples[,.(run_accession,biosample=public$sample_accession,label,condition,stage,rep,
     collection=collection_date,sex,age,read_count=public$spots,base_count=public$bases)]
panel <- cbind(panel,links[match(samples$run_accession,run_accession),!"run_accession"],
      public[,.(original1=md51,original2=md52)])
setorder(panel,-stage,rep,condition)
paired <- panel[,.(libraries=.N,conditions=uniqueN(condition),sexes=uniqueN(sex),
              dates=uniqueN(collection)),by=.(stage,rep)]
stopifnot(all(paired[,libraries==2L & conditions==2L & sexes==1L & dates==1L]))
print(paired)
write_precise(panel,file.path(out,"mask_h3k27_libraries.tsv"))
sources <- c(metadata,adult_file,early_file,archives)
write_precise(data.table(path=sources,sha256=vapply(sources,digest::digest,"",file=TRUE,algo="sha256")),
              file.path(out,"mask_h3k27_sources.tsv"))

# 29v03.3  Randomize paired blocks before checking how far processing reached ----
# One block per stratum preserves mate identity. A wraparound
# creates two intervals in the same stratum. Keep the three
# unprocessed plans separate from completed mappings.
spans <- rbindlist(lapply(seq_len(nrow(panel)),function(i)
   choose_blocks(panel$run_accession[i],panel$read_count[i],seed,strata,size)))
print(spans[run==panel$run_accession[1L] & stratum==14L])
runs <- panel$run_accession
files <- file.path(staged,runs)
status <- panel[,.(run=run_accession,stage,condition,rep,
      archive_local=file.exists(file.path(files,paste0(runs,".sra"))) |
                file.exists(file.path(raw,paste0(runs,".sra"))),
      trimmed_local=file.exists(file.path(files,"trimmed1.fq")) & file.exists(file.path(files,"trimmed2.fq")),
      completed=file.exists(file.path(aligned,paste0(runs,"_complete.json"))))]
status[,measured:=file.exists(file.path(aligned,paste0(run,".parquet")))]
stopifnot(all(status$completed==status$measured),all(spans[,sum(n),by=run]$V1==strata*size))
print(status[,.(planned=.N,mapped=sum(completed),available=sum(trimmed_local)),by=.(stage,condition)])
write_precise(spans,file.path(out,"ranges.tsv"))
write_precise(status,file.path(out,"availability.tsv"))
cat("Saved",nrow(panel),"plans and",sum(status$completed),"completed remapping records in",out,"\n")
