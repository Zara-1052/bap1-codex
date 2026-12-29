# Rscript verification/external/check_68nt11.R
# The original plot dataset copies 10-digit cortex estimates.
source("verification/external/nano_compare.R")
folder <- "68_tissues/figures"
keys <- c("version","kind","group","estimate","measure")
ev <- compare_nano(folder,"tissue_figure.tsv",keys,interval_fields,2e-9,5.1e-10)
b <- read_tsv(file.path(nano_reference,"tissue_figure.tsv"))
x <- data.table::fread(file.path(folder,"tissue_positions.tsv"),data.table=FALSE,
      colClasses=c(signed="character"))
tags <- function(d) do.call(paste,d[keys])
z <- b[match(tags(x),tags(b)),]
left <- ifelse(z$kind=="dyad",-4.05,-2.1)
right <- ifelse(z$kind=="dyad",3.7,7.13)
stopifnot(!anyNA(z),nrow(z)==24,all(x$signed==sprintf("%+.2f",z$value)),
          all(x$lo>=left),all(x$hi<right),all(x$label_x<right),
          max(abs(x$label_x-z$hi-.033*(right-left)))<1e-8,
          max(abs(x$y-x$center-ifelse(z$measure=="ACE_H",.18,-.18)))<1e-12)
save_comparison(ev,"verification/external/68nt11.tsv")
