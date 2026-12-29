# Rscript verification/contacts/check_34t5.R
# The cohort study retained full-precision gains. Check values to
# 1e-9 as in 34k1, without the extra ten-digit export term. Require
# exact positions and directions. Repeat the eight links back to 34r3.
source("verification/contacts/axis_comparison.R")
prior <- "../investigations/cohorts/results"
key <- c("n_pairs","include_me3","metric","batch","add","full")
checks <- list()
for (file in c("regional.tsv","regional_chromosomes.tsv.gz")) {
    a <- fread(file.path(axis_tables,file))
    b <- fread(file.path(prior,file))
    for (x in list(a,b)) x[, direction := sign(increment)]
    fields <- if ("chrom" %in% names(a)) c(key,"chrom") else key
    checks[[file]] <- check_columns(a,b,file,fields,tolerance = 1e-9,exact = c("n","positive","direction"))
}
main <- fread(file.path(axis_tables,"regional.tsv"))[
    include_me3 == TRUE & n_pairs == "five" & batch == "response" & add %in% c("H2Aub","PC1")]
other <- fread(file.path(axis_tables,"rna_adjust_gains.tsv"))[
    cohort == "all" & model2 == "base_RNA_P" & model1 %in% c("base_RNA","base_RNA_P_noU"),
    .(metric = outcome,add = ifelse(model1 == "base_RNA","PC1","H2Aub"), increment = delta_q2)]
checks$cohort <- check_columns(main,other,"34r3 linked estimates",c("metric","add"),tolerance = 1e-8)
write_comparisons(checks,"34t5.tsv")
