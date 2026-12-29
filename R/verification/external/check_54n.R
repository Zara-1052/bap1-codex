# Rscript verification/external/check_54n.R
# Performance of the linked analyses and rendered point order.
# As for 54m, allow 1e-8 points on slopes and intervals and keep
# counts exact. Text display of reported fractions may round decimals.
source("verification/core/compare.R")
tables <- "54_tissue/tables"
x <- read_tsv(file.path(tables,"gu_display.tsv"))
points <- read_tsv(file.path(tables,"gu_plot_points.tsv"))
reference <- read_tsv("../investigations/sequence/results/gu_display.tsv")
precise <- c("fraction","reported","lambda_fraction","pUC19_percent","pUC19_slope",
             "marginal_TM","marginal_TM_lo","marginal_TM_hi","gap","gap_lo","gap_hi",
             "shifted_negative","shifted_negative_lo","shifted_negative_hi")
input <- compare_tables(x,reference,"display","run",precise,1e-8)
expected <- reference
expected$x <- match(reference$genotype,c("WT","3a1KO","3a2KO","3a1dN"))-1+
     (match(reference$material,c("cortex","neurons"))-1.5)*.35+c(-.048,.048)[reference$rep]
plot <- compare_tables(points,expected,"symbols","run",precise,1e-8)
stopifnot(!anyDuplicated(points$x),nrow(points)==16L,
       !any(points$pUC19_percent<65 | points$pUC19_percent>103),
       min(points$pUC19_slope,points$marginal_TM_lo)> -4,
       max(points$pUC19_slope,points$marginal_TM_hi)<28)
save_comparison(rbind(input,plot),"verification/external/54n.tsv")
