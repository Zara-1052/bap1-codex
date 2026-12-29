# Rscript verification/rna/check_97r_examples.R from research/R in mariner_env
path <- "97_rna_discussion/README.md"
lines <- readLines(path)
code <- lines[(which(lines=="~~~r")+1L):(which(lines=="~~~")-1L)]
source(textConnection(code),echo=TRUE,local=new.env())
