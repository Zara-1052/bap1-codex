# From research/R   Rscript verification/rna/check_65m12_13.R
source("verification/rna/meth_context_checks.R")
analysis <- file.path(capture4,"analysis")
a <- read4("relabeling_35.tsv")
old <- read4("relabeling_35.tsv.parquet",analysis)
# Unnamed splits use empty text in the in-memory pandas table. The
# historical and R file readers both decode that field as missing.
old$label[old$label==""] <- NA_character_
checks <- list(check4("all 35 splits",a[names(old)],expected=old,
                       exact=c("partition","rank_ms","rank_ge2")))
printed <- read4("relabeling_35.tsv",old4)
checks[[2]] <- check4("relabeling_35.tsv",print_fields(a[names(old)],6),expected=printed)
b <- read4("extract_ranks.tsv")
b$value <- round(b$value,4)
b$median_other <- round(b$median_other,4)
checks[[3]] <- check4("v2_relabel35.tsv",b,key=c("context","mark","region","stat","factor"))
c <- read4("extract_orthogonal.tsv")
for (field in c("G","S","B","null_min","null_max")) c[[field]] <- round(c[[field]],3)
checks[[4]] <- check4("v3_orthogonal.tsv",c,key=c("context","mark","region","stat"))
finish4(checks,"12_13_labels")
