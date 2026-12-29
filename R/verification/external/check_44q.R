# Rscript verification/external/check_44q.R
# Panel A, B and D numbers were read through 9-digit text columns.
# Check display ranges and displayed decimals as well as numerical values.
source("verification/core/compare.R")
actual <- read_tsv("44_valleys/tables/panel_data.tsv")
expected <- read_tsv("../investigations/valleys/results/panel_data.tsv")
align <- function(z) {
  z$id <- paste(z$figure,z$group,z$model,z$measure)
  stopifnot(!anyDuplicated(z$id))
  z$display <- ifelse(z$figure=="A-B",sprintf("%.1f",z$value),ifelse(z$figure=="C",sprintf("%.1f",z$delta),""))
  z
}
x <- align(actual)
y <- align(expected)
fields <- c("fraction","contribution","value","lo","hi","min_split","max_split","high","low",
            "delta","smallest","largest","ess1","ess0","max_error")
stopifnot(all(x$lo[x$figure=="D"]>= -44),all(x$hi[x$figure=="D"]<=9),
          all(x$lo[x$figure=="A-B"]>=0),all(x$hi[x$figure=="A-B"]<=48),
          all(x$lo[x$figure=="C"]>= -14),all(x$hi[x$figure=="C"]<=3.2))
save_comparison(compare_tables(x,y,"acquisition","id",fields,atol=2e-10,rtol=5.01e-9),
                "verification/external/44q.tsv")
