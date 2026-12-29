# 65_gst_young/section_65gy11b_balanced_splits.R
# With two controls and two mutants, how unusual is a large PC1 correlation?
# Unit    One balanced genotype assignment to the four P12 libraries.
# Inputs  65gy11 scores on the adult and P13 regions.
# Outputs 65_gst_young/tables/p12_pc_splits.tsv.
# From research/R run   Rscript 65_gst_young/section_65gy11b_balanced_splits.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
young <- function(file) read_gst(file,young_tables)

# 1. The historical statement about P12 concerned visual clustering with
# only four libraries. Enumerate the six balanced assignments on
# each reported PC1, comparing the absolute correlation.
scores <- young("pca_scores.tsv")
splits <- lapply(c("adult","p13"),function(set) {
  d <- scores[scores$set==set & scores$libs=="P12",]
  observed <- d$genotype=="mut"
  threshold <- abs(cor(d$PC1,as.integer(observed)))
  bind_rows(lapply(combn(seq_len(nrow(d)),2,simplify=FALSE),function(i) {
    binary <- seq_len(nrow(d)) %in% i
    r <- cor(d$PC1,as.integer(binary))
    data.frame(set,assignment=paste(d$track[i],collapse=","),observed=identical(binary,observed),
               r,in_tail=abs(r)>=threshold-1e-12)
  }))
})
splits <- bind_rows(splits)
print(splits %>% group_by(set) %>% summarise(attained=mean(in_tail)))
write_precise(splits,file.path(young_tables,"p12_pc_splits.tsv"))
cat("Saved P12 label checks in",young_tables,"\n")
