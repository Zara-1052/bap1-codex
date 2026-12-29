# Rscript verification/external/check_48c.R
# Full dense real-data OLS with dummies. Use the original cross-check's
# 1e-7 absolute bound and require all signed decisions to agree.
source("verification/core/compare.R")
x <- read_tsv(file.path(Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables"),"four_rna_check.tsv"))
y <- read_tsv("../investigations/inside_genes/results/four_rna_check.tsv")
z <- read_tsv("../investigations/polycomb/results/methyl_gene_age.tsv")
z <- data.frame(contrast=z$contrast,roster=z$subset,age=z$age,value=z$estimate,lo=z$individual_low,
          hi=z$individual_high,df=z$individual_df,joint=z$full_adjusted)
audit <- function(a,b,tag) {
  for (f in c("value","lo","hi","joint")) {
    a[[paste0(f,"_sign")]] <- sign(a[[f]])
    b[[paste0(f,"_sign")]] <- sign(b[[f]])
  }
  compare_tables(a,b,tag,c("contrast","roster","age"),c("value","lo","hi","df","joint"),atol=1e-7)
}
save_comparison(rbind(audit(x,y,"library_check"),audit(x,z,"earlier_age")),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"48c.tsv"))
