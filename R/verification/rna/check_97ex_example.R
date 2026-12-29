# Rscript verification/rna/check_97ex_example.R from research/R in mariner_env
lines <- readLines("97_explanations/README.md")
s <- which(lines=="```r")
e <- which(lines=="```")
stopifnot(length(s)==1L,length(e)==1L,s<e)
source(textConnection(lines[(s+1):(e-1)]),local=new.env(),echo=TRUE)
