# 27_esc/section_27b_references.R
# Which two species could each ChIP-Rx fragment map to?
# Unit: a contig in the Drosophila Release 6 or either mm10 alignment index.
# Inputs: retained NCBI fly archive and assembly report, the two mouse
# indexes in 04b, the original portable Bowtie 1 and mariner Bowtie 2.
# Outputs: tables/sources reference and software receipts, fresh temporary
# dm6 index in BAP1_CONWAY_TMP. It is optional for the downstream tables.
# Working directory: research/R
# Rscript 27_esc/section_27b_references.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/polycomb/conway")
prefix <- "GCF_000001215.4_Release_6_plus_ISO1_MT"
report <- file.path(archive,paste0(prefix,"_assembly_report.txt"))
genome <- file.path(archive,paste0(prefix,"_genomic.fna.gz"))
hard <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"
full <- file.path(work,"reference_data/mm10_full/mm10")
temporary <- Sys.getenv("BAP1_CONWAY_TMP",file.path(Sys.getenv("TMPDIR",tempdir()),"conway_rebuilt"))
dest <- file.path(temporary,"reference")
out <- "27_esc/tables/sources"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
sha <- function(file) digest::digest(file=file,algo="sha256",serialize=FALSE)

# 27b.1  Validate both sequence length and identity before alignment ----
checks <- fread(file.path(archive,"dm6_md5sum.txt"),header=FALSE,col.names=c("md5","file"))
paths <- c(report,genome)
wanted <- checks$md5[match(basename(paths),sub("^[.]/","",checks$file))]
stopifnot(all(unname(tools::md5sum(paths))==wanted))
headings <- readLines(report)
records <- fread(text=paste(headings[!startsWith(headings,"#")],collapse="\n"),header=FALSE,sep="\t")
stopifnot(all(records$V6=="="),!anyDuplicated(records$V5),!anyDuplicated(records$V7))
fly <- records[,.(refseq=V7,genbank=V5,ucsc=V10,length=V9)]
seqs <- Biostrings::readBStringSet(genome,format="fasta")
names(seqs) <- sub(" .*","",names(seqs))
lengths <- Biostrings::width(seqs)
stopifnot(!anyDuplicated(names(seqs)),setequal(names(seqs),fly$refseq),
          all(lengths==fly$length[match(names(seqs),fly$refseq)]))
file <- file.path(dest,"dm6.fa")
con <- file(file,open="w")
for (i in seq_along(seqs)) writeLines(c(paste0(">",names(seqs)[i]),as.character(seqs[[i]])),con)
close(con)
cat("Drosophila",nrow(fly),"sequences",sum(fly$length),"bp",sha(file),"\n")
write_precise(fly,file.path(out,"conway_fly.tsv"))

# 27b.2  Rebuild the spike-in index with the original options ----
# The two mouse references come from the retained assemblies. Their
# autosomal lengths agree even where the hard-masked reference has Ns.
builder <- Sys.which("bowtie2-build")
inspect <- Sys.which("bowtie2-inspect")
fly_prefix <- file.path(dest,"dm6")
settings <- c("--threads",1L,"--seed",1L,"-f",file,fly_prefix)
cat(builder,paste(settings,collapse=" "),"\n")
status <- system2(builder,settings)
stopifnot(status==0L)
reference <- function(organism,index) {
  lines <- system2(inspect,c("--summary",index),stdout=TRUE)
  records <- grep("^Sequence-",lines,value=TRUE)
  parts <- tstrsplit(records,"\t",fixed=TRUE)
  data.table(organism=organism,contig=sub(" .*","",parts[[2L]]),length=as.numeric(parts[[3L]]))
}
contigs <- rbind(reference("fly",fly_prefix),reference("hard",hard),reference("full",full))
stopifnot(!anyDuplicated(contigs,by=c("organism","contig")),
   setequal(contigs[organism=="fly",contig],fly$refseq),all(fly$length==
      contigs[organism=="fly",length][match(fly$refseq,contigs[organism=="fly",contig])]))
mouse <- dcast(contigs[organism!="fly"],contig~organism,value.var="length")
stopifnot(all(mouse$hard==mouse$full),!any(fly$refseq %in% mouse$contig))
write_precise(contigs,file.path(out,"reference_contigs.tsv"))
digest_index <- function(organism,index) {
  names <- sort(Sys.glob(paste0(index,".*.bt2")))
  stopifnot(length(names)==6L)
  data.table(organism=organism,path=names,sha256=vapply(names,sha,""),bytes=file.size(names))
}
recovered <- digest_index("fly",fly_prefix)
original <- digest_index("fly",file.path(archive,"dm6"))
stopifnot(identical(recovered$sha256,original$sha256),identical(recovered$bytes,original$bytes))
write_precise(rbind(original,digest_index("mouse",hard)),file.path(out,"conway_reference.tsv"))
write_precise(rbind(original,digest_index("mouse",full)),file.path(out,"conway_full_reference.tsv"))
write_precise(recovered[,path:=basename(path)],file.path(out,"rebuilt_fly.tsv"))

# 27b.3  Identify the exact portable mapper ----
# The initial probe used Bowtie 1.2.3. A list of archived compatible
# releases is useful if the original executable switches in the future.
tools <- file.path(archive,"tools")
info <- jsonlite::read_json(file.path(archive,"bowtie.json"),simplifyVector=FALSE)
versions <- rbindlist(lapply(info$files,function(x) {
  if (!startsWith(x$basename,"linux-64/") || !x$version %in% c("1.2.2","1.2.3","1.3.0","1.3.1")) return(NULL)
  data.table(build=x$basename,version=x$version,bytes=x$size,
             sha256=if(is.null(x$sha256)) NA_character_ else x$sha256,
             requirements=paste(unlist(x$attrs$depends),collapse=", "))
}))
versions[,local:=file.exists(file.path(tools,basename(build)))]
write_precise(versions,file.path(out,"bowtie_options.tsv"))
print(versions[local==TRUE])
executables <- c(file.path(tools,c("bowtie-align-s","bowtie-inspect-s")),Sys.which(c("bowtie2","fastp")))
receipt <- data.table(program=executables,sha256=vapply(executables,sha,""))
write_precise(receipt,file.path(out,"mapper_files.tsv"))
cat("Saved assembly and mapper identities in",out,"\n")
