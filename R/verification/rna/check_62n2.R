# From research/R after replay_62n2.py   Rscript verification/rna/check_62n2.R
source("verification/rna/mixture_tables.R")
files <- c("geo_checked.tsv","geo_panels.tsv")
checks <- lapply(files,check62)
for (label in c("qc","confirmed_qc")) for (file in files) {
  key <- paste0(label,"_",file)
  checks[[key]] <- check62(key,read62(key,"verification/rna/iterations/62_geo"),read62(file,reference62))
}
write_checks(do.call(rbind,checks),"verification/rna/62n2.tsv")
