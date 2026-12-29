# 65_methylation_context/context_inputs.R
# Six distinct GENCODE vM25/mm10 BEDs. A tested row keeps its zero-based
# position in its own file, even if a second row has identical coordinates.
source("shared/measurements.R")
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
modality <- file.path(repos,"mariner_hi-c/biomodal/downstream/modality")
result_dir <- file.path(modality,"outputs/run-5/outputs_CG/Results")
tables <- Sys.getenv("METH4_TABLES","65_methylation_context/tables")
historical <- Sys.getenv("METH4_HISTORY","65_methylation_context/historical")
tabix <- Sys.getenv("TABIX","/data2/codex/work/environments/mariner_env/bin/tabix")
data.table::setDTthreads(1L)
contexts <- c("genes","shores","shelves","promoters","cgi","tss")
annotation <- setNames(c("genes","cpg_shores","cpg_shelves","promoters","cpg_islands","tss_region"),contexts)
calls_date <- setNames(paste0("20260402_",c("191818","191531","191227","192045","191006","192302")),contexts)
profiles_date <- setNames(paste0("20260402_",c("190326","190138","185949","190513","185802","190700")),contexts)
autosomes <- as.character(1:19)
marks <- c("mc","hmc")
keys <- c("Chromosome","Start","End")
arm_key <- function(d) paste(d$Chromosome,d$Start,d$End,sep="/")
context_label <- function(name) ifelse(name=="cgi","islands",name)
file_stem <- function(context) paste0("gencode.vM25.mouse.",annotation[context],".annotation")
annotation_file <- function(context) file.path(modality,"mm10",paste0(file_stem(context),".bed.gz"))
bed_file <- function(context,mark) {
  date <- calls_date[context]
  file.path(result_dir,file_stem(context),paste0("DMR_",date),paste0("DMR_",mark,"_control__mutant_",date,".bed"))
}
fraction_file <- function(context,mark) {
  date <- profiles_date[context]
  file.path(result_dir,file_stem(context),paste0("Extract_",date),
            paste0("Extract_",mark,"_regional-frac_",date,".tsv.gz"))
}
read_bed <- function(path) read.delim(path,check.names=FALSE,quote="",colClasses=c(Chromosome="character"),
                                      na.strings=c("NA","","nan"))
read_meta <- function() read.delim(file.path(tables,"sample_order.tsv"))
# Indexed inputs are one-based forward-C coordinates in the quant release.
# Map to zero-based positions before any comparisons with these BEDs.
quant_file <- function(id) file.path(repos,"quant_CG_adult",paste0(id,".genome.modc_quant.tsv.gz"))
quant_calls <- function(id,chrom) {
  cmd <- paste(shQuote(tabix),shQuote(quant_file(id)),chrom)
  q <- data.table::fread(cmd=cmd,sep="\t",header=FALSE,data.table=FALSE,
          colClasses=c("character",rep("integer",6),"character"),
          col.names=c("chrom","base","modified","m","h","unmodified","total","strand"))
  stopifnot(all(q$chrom==chrom),all(q$strand=="."),all(diff(q$base)>0L),
            all(q$modified+q$unmodified<=q$total),all(q$m+q$h<=q$modified))
  q$pos0 <- q$base-1L
  q
}
# Use raw sums within a pool. Only pool averages give each of the eight
# samples equal weight. Missing classified calls leave a missing fraction.
pool_matrix <- function(d,field,ids) {
  m <- as.matrix(d[paste0(ids,"|",field)])
  colnames(m) <- ids
  m
}
mark_fraction <- function(d,field,ids) {
  n <- pool_matrix(d,"n",ids)
  n[n==0L] <- NA
  pool_matrix(d,field,ids)/n
}
region_counts <- function(context) readRDS(file.path(tables,paste0("counts_",context,".rds")))
regional_extract <- function(context,mark) {
  x <- read_bed(fraction_file(context,mark))
  suffix <- paste0("_num_",mark,"_region_frac")
  columns <- names(x)[endsWith(names(x),suffix)]
  y <- as.matrix(x[columns])
  colnames(y) <- sub(suffix,"",columns,fixed=TRUE)
  stopifnot(ncol(y)==8L,!anyDuplicated(colnames(y)),setequal(colnames(y),read_meta()$sample_id))
  list(rows=x[setdiff(names(x),columns)],fraction=y)
}
# Return orthogonal ±1 contrasts in the order of a given measurement
# matrix. A coefficient in these units is half a group mean difference.
pool_contrasts <- function(meta) {
  G <- ifelse(meta$condition=="mutant",1,-1)
  S <- ifelse(meta$sex=="male",1,-1)
  B <- ifelse(meta$batch==2,1,-1)
  design <- cbind(G,S,B,GxS=G*S,GxB=G*B,BxS=B*S,GxBxS=G*B*S)
  stopifnot(all(crossprod(design)==diag(8,7)),all(colSums(design)==0))
  design
}
