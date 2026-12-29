# 29_coding/section_29c09_library_key.R
# Which libraries distinguish age, genotype, and simple read-depth differences?
# Unit    One local BAM or verified public fragment file, with a distinct condition and preparation.
# Inputs  20a public and local registrations, 25w1 RING1B sheet, Parmar metadata, laboratory me1 sheet.
# Outputs 29_coding/tables/ libraries.tsv, bam_sources.tsv and parmar_libraries.tsv.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c09_library_key.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
source("45_acquisition/parmar_metadata.R")
source("shared/formats.R")
out <- "29_coding/tables"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses="character",na.strings="NA")
local <- fread("20_fragments/tables/local_bams.tsv",na.strings="NA")
ring <- fread("25_ring1b/tables/libraries.tsv")
sheet <- fread("/data2/rs_256/workdir/DPA/samplesheets/K27me1_instance_peakonly.csv")
normal_folder <- file.path(retained,"polycomb/parmar")

# 29c09.1  Reconstruct the two BAM sources ----
# The April pair in the RING1B panel is a separate earlier-batch
# comparison. P12 labels are tied to both an accession and a BAM.
young <- public[startsWith(xml_title,"H3K27me3_early")]
p12 <- local[match(young$public_name,sample)]
stopifnot(all(p12$run==young$run_accession),all((p12$gt=="ctrl")==endsWith(young$xml_title,"control")),
          identical(p12$sample,young$public_name))
bams <- rbind(
   ring[,.(sample,stage="adult",mark="ring",condition=cond,rep=Replicate,
           role=ifelse(primary,"primary","earlier_batch"),bam=bamReads)],
   p12[,.(sample,stage="P12",mark="me3",condition=gt,
          rep=as.integer(sub(".*([0-9])$","\\1",sample)),role="primary",bam)])
bams[,bytes:=file.size(bam)]
stopifnot(!anyDuplicated(bams$sample),!anyDuplicated(bams$bam),!anyNA(bams$bytes))
write_precise(bams,file.path(out,"bam_sources.tsv"))

# 29c09.2  Verify normal cerebellar samples without trusting titles ----
# Experiment titles contain spreadsheet references. Read the SRA and BioSample
# entries themselves. The four reference libraries are all male.
registered <- as.data.table(parmar_panel("H3K27me1",normal_folder))
normal <- registered[,.(accession=run_accession,biosample=sample,label=public_name,rep,stage,
        sample=label,tissue,sex,strain,collection,experiment_title=title,layout="paired",
        originals=paste0(public_name,"R1.fastq.gz,",public_name,"R2.fastq.gz"),
        reads=spots,bases,url=archive,md5,size=bytes)]
setorder(normal,rep,-stage)
me1 <- public[startsWith(xml_title,"H3K27me1_late")]
stopifnot(nrow(me1)==8L,!any(normal$collection %in% me1$collection_date),
          !any(normal$biosample %in% me1$sample_accession),
          !any(c(registered$original1,registered$original2) %in% c(me1$md51,me1$md52),na.rm=TRUE))
print(normal[,.(accession,biosample,label,rep,stage,experiment_title,reads)])
write_precise(normal,file.path(out,"parmar_libraries.tsv"))
xml_sources <- file.path(normal_folder,c("biosample.xml","sra.xml","ena.tsv","analysis.tsv"))
write_precise(data.table(path=xml_sources,sha256=fingerprint(xml_sources)),file.path(out,"parmar_sources.tsv"))

# 29c09.3  Identify the count sets from the public assay labels ----
# Most marks have an equal number of controls and mutants. All four
# H3K4me3 controls and all three mutants enter the historical count
# panel, so never construct a fourth mutant. The optional ub analysis
# is kept separate from the completed historical panels.
marks <- c(adult="H3K27me3",me1="H3K27me1",ac="H3K27ac",ub="H2AK119ub",k4="H3K4me3")
panels <- rbindlist(lapply(names(marks),function(name) {
  x <- public[startsWith(xml_title,paste0(marks[name],"_late_"))]
  stopifnot(nrow(x)>0L,all(x$tissue=="cerebellum"),
            all(grepl("Ctrl",x$public_name)==endsWith(x$xml_title,"control")))
  data.table(assay=name,id=x$run_accession,label=x$public_name,
      condition=ifelse(endsWith(x$xml_title,"control"),"ctrl","mut"),
      rep=as.integer(sub(".*([0-9])$","\\1",x$public_name)),role="primary",
      age=x$age,sex=x$sex,collection=x$collection_date,
      folder=if (name=="adult") "polycomb/fragments" else "fragments",source="retained")
}))
local_sources <- bams[,.(assay=ifelse(mark=="me3","early","ring"),id=sample,label=sample,
     condition,rep,role,folder="polycomb/bam_fragments",source="20b")]
for (field in c("age","sex","collection")) {
  from <- if (field=="collection") "collection_date" else field
  local_sources[,(field):=public[[from]][match(label,public$public_name)]]
}
reference <- normal[,.(assay="normal",id=accession,label,condition=stage,rep,role="normal",age=stage,
                sex,collection,folder="polycomb/parmar",source="retained")]
libraries <- rbindlist(list(panels,local_sources,reference),use.names=TRUE)
setorder(libraries,assay,condition,rep)
libraries[,key:=id]
libraries[,path:=file.path(retained,folder,paste0(id,".parquet"))]
stopifnot(all(file.exists(libraries$path)),!anyDuplicated(libraries$key),!anyDuplicated(libraries$label))
print(libraries[,.N,by=.(assay,condition)])
metadata <- libraries[assay=="me1"]
setorder(sheet,Condition,Replicate)
dates <- paste0("20",substr(basename(sheet$bamReads),1,6))
stopifnot(all(sheet$Factor=="H3K27me1"),all(metadata$condition==sheet$Condition),
  all(metadata$rep==sheet$Replicate),all(gsub("-","",metadata$collection)==dates),
  all(metadata$age==rep(c("P63","P63","P78","P78"),2L)),
  all(metadata$sex==rep(c("male","female","male","male"),2L)))
balance <- libraries[!assay %in% c("ring","normal","k4"),.(n=.N,dates=uniqueN(collection),sexes=uniqueN(sex)),
                     by=.(assay,rep)]
stopifnot(all(balance$n==2L & balance$dates==1L & balance$sexes==1L))

# 29c09.4  Save the original product identities, separately from
# the fresh BAM-derived paths selected at the time of the recount.
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
fragment_rows <- function(path) {
  reader <- pq$ParquetFile(path)
  on.exit(reader$close())
  as.numeric(reticulate::py_to_r(reader$metadata$num_rows))
}
libraries[,expected:=vapply(path,fragment_rows,0)]
libraries[,sha256:=fingerprint(path)]
libraries[,extension:=assay=="ub"]
write_precise(libraries,file.path(out,"libraries.tsv"))
cat("Saved identities and fragment depths for",nrow(libraries),"libraries in",out,"\n")
