# Rscript verification/contacts/check_90i2.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables"
registry <- fread(file.path(study,"results/rna_stream_inputs.tsv"))
actual <- fread(file.path(out,"stream_sources.tsv"))
prior <- registry[,.(library=name,accession,method=ifelse(source=="ena","sra",source),
                     streams=ifelse(source=="ena",1L,2L))]
check <- list(check_columns(actual,prior,"registered inputs",keys=c("library","accession")))
# Cross-check status snapshots against independent timestamped command logs.
attempts <- fread(file.path(out,"stream_attempts.tsv"))
history <- unlist(lapply(file.path(study,"logs",c("rna_stream_validation.log","rna_stream_main.log",
                      "rna_stream_ena.log","rna_sra_stream.log")),readLines))
for (file in list.files(file.path(study,"logs/rna_status"),"[.]status$",recursive=TRUE,full.names=TRUE)) {
    line <- readLines(file)[1]
    if (grepl("interleaved",line)) next
    if (!line %in% history) stop("Status absent in source logs ",file)
}
stopifnot(nrow(attempts)==56L,sum(attempts$failed)==8L,sum(attempts$companion)==2L)
check[[2]] <- check_columns(attempts[failed==TRUE,.(n=.N,length_ok=sum(bytes==logged_expectation,na.rm=TRUE),
                                                    logged_failure=sum(decode!=0)),by=method],
           data.table(method=c("ena","s3"),n=4L,length_ok=0L,logged_failure=4L),"failed requests",keys="method")
write_comparisons(check,"90i2.tsv")
