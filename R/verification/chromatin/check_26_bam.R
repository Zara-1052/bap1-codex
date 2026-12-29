# verification/chromatin/check_26_bam.R
# Recount the three reported examples with the exact historical flag
# tests, independently of 20b's query-name collation and duplicate checks.
# Working directory: research/R
# Rscript verification/chromatin/check_26_bam.R
source("verification/chromatin/compare_tables.R")
ref <- "../reviews/opus_audit/rederive_me3_compartment/verify/logs"
ids <- c("Ring1Bctrl4","H3K27me3EarlyMut2","H2AK119ubEarlyMut4")
registered <- fread("25_assays/tables/library_key.tsv")[match(ids,library)]
sam <- Sys.which("samtools")
stopifnot(nzchar(sam))
print(system2(sam,"--version",stdout=TRUE)[1L])
chroms <- paste0("chr",1:19)
count <- function(bam,flag,expr=NULL) {
  args <- c("view","-c","-@",2L,"-f",flag,if (!is.null(expr)) c("-e",shQuote(expr)),bam,chroms)
  cat(sam,paste(args,collapse=" "),"\n")
  x <- system2(sam,args,stdout=TRUE)
  stopifnot(is.null(attr(x,"status")),length(x)==1L)
  as.integer(x)
}
fresh <- rbindlist(lapply(seq_along(ids),function(i) {
  bam <- registered$bam[i]
  # Proper pair (2) plus first (64) or second (128) in the template.
  data.table(library=ids[i],read1=count(bam,66L),positive=count(bam,66L,"tlen>0"),
             negative=count(bam,66L,"tlen<0"),read2=count(bam,130L))
}))
fresh[,zero:=read1-positive-negative]
stopifnot(all(fresh$read1==fresh$read2),all(fresh$zero==0L))
qc <- rbindlist(lapply(ids,function(id)fread(file.path("20_fragments/tables/bam_counts",paste0(id,".tsv")),select=c("sample","read1","historical"))))
stopifnot(identical(ids,qc$sample),all(qc$read1==fresh$read1),all(qc$historical==fresh$positive))
fwrite(fresh,"verification/chromatin/26_bam_counts.tsv",sep="\t")
strings <- readLines(file.path(ref,"f1_bam_counts.log"))
rows <- grep("read1 proper",strings,value=TRUE)
# Extract the integer after each named field without counting a flag.
read_names <- function(s,key) as.integer(sub(paste0(".*",key,"=([0-9]+).*"),"\\1",s))
old <- data.table(library=ids[1:2],read1=read_names(rows,"\\(-f66\\)"),positive=read_names(rows,"tlen>0"),
                  negative=read_names(rows,"tlen<0"),read2=read_names(rows,"\\(-f130\\)"),
                  zero=read_names(rows,"tlen==0"))
compare_tables("26_proper_pairs",fresh[1:2],old,"library")
o2 <- grep("read1 proper",readLines(file.path(ref,"f1_o2_input_check.log")),value=TRUE)
value <- data.table(library=ids[3L],read1=read_names(o2,"read1 proper"),positive=read_names(o2," tlen>0"))
compare_tables("26_P12_proper",fresh[3L,.(library,read1,positive)],value,"library")
print(fresh)
