# Rscript verification/contacts/check_92l.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/routes"
u <- "../reviews/opus_audit/upstream/results"
checks <- list()
mapping <- c(public_receipts="A_public_parquets",bam_headers="B_lab_bams",me3_copies="C_me3_adult_copies")
for (k in names(mapping)) {
    a <- fread(file.path(d,paste0(k,".tsv")),na.strings=c("NA",""))
    b <- fread(file.path(u,paste0("inline_checks_",mapping[k],".tsv")),na.strings=c("NA",""))
    key <- switch(k,public_receipts="run",bam_headers="out",me3_copies="file")
    checks[[k]] <- check_columns(a,b,k,keys=key,tolerance=1e-14,
        exact=setdiff(names(b),c("proper_frac","mapq30_frac","fastp_q30","fastp_dup_rate","chrY_over_chrX")))
}
record <- fread("../investigations/polycomb/results/records/retained.tsv")[component=="fragments"]
copies <- fread(file.path(d,"me3_copies.tsv"))
checks$hash <- check_columns(copies[,.(path=paste0("fragments/",basename(file)),sha256)],
           record[,.(path,sha256)],"polycomb record",keys="path")
write_comparisons(checks,"92l.tsv")
