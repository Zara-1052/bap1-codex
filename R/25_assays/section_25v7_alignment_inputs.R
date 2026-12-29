# 25_assays/section_25v7_alignment_inputs.R
# Why would the earlier alignment stop even though a completed record survives?
# Historical input decisions. Use 25e3 for the scientific identity check.
# Unit: one adult H3K27me3 submission and its two local fragment products.
# Inputs: 20a public metadata, 25e3 QC table, EC2 scratch file presence
# and the two retained sets of fragment Parquets.
# Outputs: tables/revisions/first_reports/ sample inputs and restart decisions.
# This section reads local files only.
# Working directory: research/R
# Rscript 25_assays/section_25v7_alignment_inputs.R

library(data.table)
setDTthreads(1L)
root <- "25_assays/tables"
out <- file.path(root,"revisions/first_reports")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
alignment <- file.path(work,"scratch/opus/other_assays")
records <- "../investigations/ub_composition/other_assays/results/align_records"
source <- fread("20_fragments/tables/public_metadata.tsv",integer64="double")
qc <- fread(file.path(root,"routes/public_alignment_qc.tsv"))
adult <- source[startsWith(public_name,"H3K27me3Late")]
stopifnot(nrow(adult)==8L,all(adult$library_layout=="PAIRED"),
          all(adult$tissue=="cerebellum"),all(grepl("CUT&RUN",adult$comment,fixed=TRUE)))

# 25v7.1  Trace the submitted mates, before any trimming ----
# The first four controls and four mutants were realigned as complete
# libraries. The paired submission counts in 20a are the starting depth.
reads <- rbindlist(lapply(1:2,function(mate) {
  adult[,.(accession=run_accession,sample=public_name,spots,read=mate,
           filename=get(paste0("filename",mate)),bytes=as.numeric(get(paste0("size",mate))),
           md5=get(paste0("md5",mate)))]
}))
stopifnot(all(reads$filename==paste0(reads$sample,"R",reads$read,".fastq.gz")),
          !anyDuplicated(reads,by=c("accession","read")),all(reads$bytes>0L))
print(reads[accession=="SRR37101543"])
fwrite(reads,file.path(out,"me3_inputs.tsv"),sep="\t")

# 25v7.2  A file listing can outlive the associated measurements ----
# The original check required only a completion record to attempt the
# fragment digest. The updated route additionally required the Parquet.
# Similarly, a Bowtie marker alone need not mean a BAM still exists.
inventory <- merge(adult[,.(accession=run_accession,label=public_name,spots)],qc,
                   by=c("accession","label"),all=TRUE)
stopifnot(nrow(inventory)==8L,all(inventory$raw_pairs==inventory$spots))
inventory[,done:=file.exists(file.path(records,paste0(accession,"_complete.json")))]
inventory[,transient:=file.exists(file.path(alignment,"fragments",paste0(accession,".parquet")))]
inventory[,marker:=file.exists(file.path(alignment,"align",accession,"bowtie2.done"))]
inventory[,bam:=file.exists(file.path(alignment,"align",accession,"aligned.bam"))]
inventory[,first:=fcase(done & !transient,"missing file at digest",
                        done & transient,"check saved digest",marker & !bam,"missing BAM",
                        marker & bam,"calculate pairs",default="align reads")]
inventory[,revised:=fcase(done & transient,"check saved digest",
                          marker & bam,"calculate pairs",default="align reads")]
print(inventory[,.N,by=.(first,revised)])

# 25v7.3  Check both surviving products before using the alternative path ----
# A switch of paths alone can be tested even though the originally
# submitted reads and transient unsorted BAM are gone. Keep both hashes.
hash <- function(f) digest::digest(file=f,algo="sha256")
file <- paste0(inventory$accession,".parquet")
polycomb <- file.path(work,"retained/polycomb/fragments",file)
opus <- file.path(work,"retained/opus/fragments_me3_adult",file)
inventory[,polycomb_hash:=vapply(polycomb,hash,"")]
inventory[,opus_hash:=vapply(opus,hash,"")]
inventory[,same:=polycomb_hash==opus_hash & opus_hash==sha256]
if (any(!inventory$same)) {
  print(inventory[same==FALSE][1])
  stop("Different paired data under one accession")
}
fwrite(inventory,file.path(out,"me3_files.tsv"),sep="\t")
cat("Checked",nrow(reads),"mate identities and",nrow(inventory),
    "duplicate releases. Saved input decisions in",out,"\n")
