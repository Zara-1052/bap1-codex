# Rscript verification/external/check_45ah.R
# The original plot read 9-digit lab means and 10-digit pilot columns.
# Recreate all displayed bars, annotation thresholds and intervals.
source("verification/core/compare.R")
tables <- "45_acquisition/tables"
reference <- read_tsv("../investigations/acquisition/results/mark_figure.tsv")
x <- read_tsv(file.path(tables,"mark_figure.tsv"))
bars <- read_tsv(file.path(tables,"mark_bars.tsv"))
lines <- read_tsv(file.path(tables,"mark_lines.tsv"))
fields <- c("evoC","lo","hi","b1","b1_lo","b1_hi","b2","b2_lo","b2_hi")
ev <- list(data=compare_tables(x,reference,"values",numeric_fields=fields,rtol=5.01e-9,atol=2e-12))
for (i in seq_len(nrow(reference))) {
  z <- reference[i, ]
  counts <- as.numeric(z[c("lower","near","higher")])
  percent <- 100*counts/z$n
  b <- bars[bars$label==z$label, ]
  x <- lines[lines$label==z$label, ]
  stopifnot(identical(b$category,c("lower","near","higher")),
      all(b$text==ifelse(percent>6.5,sprintf("%.0f%%",percent),"")),
      max(abs(cumsum(percent)-b$right))<1e-12,max(abs(b$right-b$left-percent))<1e-12,
      identical(x$assay,c("evoC","b1","b2")),all(x$lo>= -16),all(x$hi<=28),
      identical(sprintf("%+.1f",x$value[1]),sprintf("%+.1f",z$evoC)))
  target <- data.frame(y=b$index[1]+c(-.2,0,.2),value=c(z$evoC,z$b1,z$b2),
                       lo=c(z$lo,z$b1_lo,z$b2_lo),hi=c(z$hi,z$b1_hi,z$b2_hi))
  ev[[z$label]] <- compare_tables(x[names(target)],target,z$label,
                  numeric_fields=names(target),atol=2e-12,rtol=5.01e-9)
}
save_comparison(do.call(rbind,ev),"verification/external/45ah.tsv")
