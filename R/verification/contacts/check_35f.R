# Rscript verification/contacts/check_35f.R
# Require exact coverage and all signs, allowing 1e-10 plus the
# decimal file limit for averaged moments and held-out residuals.
source("verification/contacts/axis_comparison.R")
out <- "35_partners/tables"
keys <- c("distance","adjust","outcome")
checks <- list(
  chromosomes = check_axis_table("partner_chromatin_by_chr.tsv.gz",c(keys,"chrom"),
        c("triples","anchors"),tolerance = 1e-10,folder = out),
  aggregate = check_axis_table("partner_chromatin.tsv",keys,c("triples","anchors","chrom_positive"),
        tolerance = 1e-10,folder = out,signs = c("scaled_gain","gain_low","gain_high","mae_saved")))
decisions <- function(folder) {
    x <- fread(file.path(folder,"partner_chromatin.tsv"))
    x[, .(distance,adjust,outcome,low = sign(win_low - .5),high = sign(win_high - .5),point = sign(win - .5))]
}
checks$wins <- check_columns(decisions(out),decisions(axis_prior),"win intervals",keys)
write_comparisons(checks,"35f.tsv")
