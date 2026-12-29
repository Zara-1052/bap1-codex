# Rscript verification/contacts/check_90ij.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables"
raw <- function(f) fread(file.path(study,"results/rna",f))
libraries <- fread(file.path(out,"rna_counts.tsv"))
features <- fread(file.path(out,"rna_features.tsv"))
stream <- fread(file.path(out,"reads/completed.tsv"))
status <- fread(file.path(out,"stream_attempts.tsv"))[method=="local" & stream_ok==TRUE]
checks <- list(check_columns(stream[library %in% status$library],status,"local file sizes",
                         keys=c("library","mate"),fields="bytes"))
# The archived 5-digit precision is applied after calculation in R.
for (v in c("floxed_depth","other_depth","floxed_vs_other_depth","frac_5_13_of_exon5_out"))
    set(libraries,j=v,value=as.numeric(sprintf("%.5g",libraries[[v]])))
features[,depth:=as.numeric(sprintf("%.5g",depth))]
b <- raw("rna_kmer_features.tsv")
u <- raw("rna_kmer_per_library.tsv")
for (fresh in c(TRUE,FALSE)) {
    x <- libraries[available==fresh]
    if (!nrow(x)) next
    tag <- if (fresh) "direct FASTQ" else "supplied early integers"
    variables <- if (fresh) names(b) else c("stage","condition","feature","kmers","depth")
    checks[[paste(tag,"features")]] <- check_columns(features[available==fresh],b[library %in% x$library],
                  paste(tag,"features"),keys=c("library","feature"),fields=variables)
    variables <- if (fresh) names(u) else setdiff(names(u),"selected_reads")
    checks[[tag]] <- check_columns(x,u[library %in% x$library],paste(tag,"coverage and junctions"),
                        keys="library",fields=variables)
}
write_comparisons(checks,"90ij.tsv")
