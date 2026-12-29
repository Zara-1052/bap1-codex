# From research/R   Rscript verification/rna/check_63d.R
source("verification/rna/check_table.R")
out <- "63_chromatin_identity/tables"
old <- "../reviews/opus_audit/genotype_sweep_chromatin"
first <- compare_sheet(read.delim(file.path(out,"parquet_counts.tsv")),
                       read.delim(file.path(old,"parquet_counts.tsv")),"public")
direct <- read.delim(file.path(out,"public_direction.tsv"))
second <- compare_sheet(subset(direct,grepl("^(H2AK119ub|H3K27ac)",library)),
                        read.delim(file.path(old,"verify/v_parquet.tsv")),"orientation",key="library")
write_checks(rbind(first,second),"verification/rna/63d.tsv")
