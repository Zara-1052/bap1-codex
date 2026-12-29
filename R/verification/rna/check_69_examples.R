# Rscript verification/rna/check_69_examples.R from research/R in mariner_env
# Re-evaluate the two saved chapter examples.
for (path in c("69_granule_dna/README.md","69_age_transfer/README.md")) {
  lines <- readLines(path)
  code <- lines[(which(lines=="~~~r")+1L):(which(lines=="~~~")-1L)]
  source(textConnection(code),echo=TRUE,local=new.env())
}
