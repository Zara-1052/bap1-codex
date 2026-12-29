source("verification/contacts/architecture.R")
items <- c("all","near","ultra","trans","u10_near","u10_trans","share")
files <- c(paste0("public_",items,".tsv.gz"), "public_contrasts.tsv","public_effects.tsv")
write_comparisons(lapply(files, verify_architecture), "36l1.tsv")
