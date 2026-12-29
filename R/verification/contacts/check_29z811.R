# Count, key and eligibility identity is exact. OLS and model table
# comparisons follow the RNA chapter (1e-9 absolute + 1e-10 relative).
# Enforce the interval, sign, probability and missingness decisions too.
source("verification/contacts/compare.R")
out <- "29_contacts/tables"
reference <- "../investigations/polycomb/results"
checks <- list()
input_log <- readLines("../investigations/polycomb/logs/zic_rna_alias.log")
genes <- fread(file.path(out,"zic_rna_genes.tsv"))
from_name <- genes[recorded_symbol %in% gene_symbol]
print(genes[!gene_symbol %in% from_name$gene_symbol])
stopifnot(nrow(from_name)==6L,identical(setdiff(genes$gene_symbol,from_name$gene_symbol),"Gm31409"))
hash <- fread(file.path(out,"zic_gtf.tsv"))
stopifnot(paste("annotation",hash$path,hash$sha256) %in% input_log)
bam <- grep("^RNAseqLate[^ ]+ .+bam [0-9]+ [[:xdigit:]]+$",input_log,value=TRUE)
published <- fread(text=paste(bam,collapse="\n"),header=FALSE,col.names=c("sample","path","bytes","index_sha256"))
checks$bam <- check_columns(fread(file.path(out,"zic_bam_sources.tsv")),published,"BAM and BAI identities")
for (file in c("zic_rna_exons.tsv","zic_rna_counts.tsv","zic_rna_tiles.tsv.gz","zic_rna_wb.tsv")) {
  checks[[file]] <- check_columns(fread(file.path(out,file)),fread(file.path(reference,file)),file)
}
checks$splice <- check_columns(fread(file.path(out,"zic_rna_splice.tsv")),
    fread(file.path(reference,"zic_rna_splice.tsv")),"intron-spanning counts",
    c("sample","gene","intron_start","intron_end"))
for (file in c("zic_rna_libraries.tsv","zic_rna_effects.tsv","zic_rna_other.tsv","zic_strand_check.tsv")) {
  a <- fread(file.path(out,file),na.strings=c("NA",""))
  b <- fread(file.path(reference,file),na.strings=c("NA",""))
  stopifnot(identical(names(a),names(b)))
  exact <- c("age_days","number_public_metadata","STAR_unique_pairs","n_control_positive","n_mut_positive","n")
  checks[[file]] <- check_columns(a,b,file,exact=exact,tolerance=1e-9,relative=1e-10)
  for (field in intersect(names(a),c("low","high","effect","log2FoldChange","ci95_low_log2","ci95_high_log2")))
    stopifnot(identical(sign(a[[field]]),sign(b[[field]])))
  for (field in intersect(names(a),c("pvalue","padj"))) stopifnot(identical(a[[field]]<.05,b[[field]]<.05))
  if ("raw_mean" %in% names(a)) stopifnot(identical(a$raw_mean>=5,b$raw_mean>=5))
}
write_comparisons(checks,"29z811.tsv")
