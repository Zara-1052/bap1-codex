# 14_perturbations/historical/section_14l_missing_libraries.R
# Does the missing-value check exclude any otherwise eligible signature genes?
# Unit    One vM10 gene row across the complete set of libraries at one age.
# Inputs  10d early normalized counts, 10e adult genomic counts and 14c effects.
# Outputs 14_perturbations/historical/{library_missing.tsv.gz,library_support.tsv}.
# From research/R run   Rscript 14_perturbations/historical/section_14l_missing_libraries.R

source("shared/precision.R")
out <- "14_perturbations/historical"
input <- "10_rna/tables"
effect <- read.delim("14_perturbations/tables/bap1_effects.tsv.gz",quote="",na.strings=c("","NA"))
adult <- read.delim(file.path(input,"adult_te_genes.tsv"))
early <- read.delim(file.path(input,"salmon_p12_adjusted_normalized_counts.tsv"))
minimum <- 10
ages <- list(adult=adult,p12=early)

# 1. The first attempted assertion required all entries to be finite.
# The adult table also keeps annotations absent from the count matrix.
# Distinguish wholly missing rows from missing values within a library.
adult_signal <- grep("^normalized_",names(adult),value=TRUE)
missing <- rowSums(is.na(adult[adult_signal]))
print(table(missing))
print(head(adult[missing>0,c("gene_id","gene_symbol","baseMean",adult_signal[1:2])]))

# 2. Recover the pre-expression screen independently of count-matrix
# membership. No missing row can supply a normalized score. If missing
# only in part, the later assertion must still fail.
checks <- list()
status <- list()
for (stage in names(ages)) {
  d <- ages[[stage]]
  fields <- if (stage=="adult") adult_signal else setdiff(names(early),"gene_id")
  ids <- if (stage=="adult") d$gene_id_unversioned else sub("[.].*$","",d$gene_id)
  stopifnot(!anyDuplicated(ids))
  n <- rowSums(!is.na(d[fields]))
  x <- effect[effect$stage==stage,]
  candidate <- is.finite(x$bap1) & x$chrom %in% paste0("chr",1:19) &
      is.finite(x$baseline) & x$baseline>=minimum
  use <- ids %in% x$gid[candidate]
  flags <- data.frame(stage,gid=ids,present=n,total=length(fields),missing_all=n==0,
           missing_part=n>0 & n<length(fields),candidate=use,retained=n==length(fields))
  checks[[stage]] <- flags
  status[[stage]] <- data.frame(stage,rows=nrow(d),initial_complete=all(flags$retained),
       all_missing=sum(flags$missing_all),part_missing=sum(flags$missing_part),
       complete_after_exclusion=!any(flags$missing_part),candidate_before=sum(candidate),
       unavailable=sum(!x$gid[candidate] %in% ids),
       candidate_after=sum(flags$retained & flags$candidate))
}
summary <- do.call(rbind,status)
print(summary)
write_precise(do.call(rbind,checks),file.path(out,"library_missing.tsv.gz"))
write_precise(summary,file.path(out,"library_support.tsv"))
cat("Saved the pre-score eligibility checks in",out,"\n")
