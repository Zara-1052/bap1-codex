# Diagnostic for first-attempt 46f and 45t outputs before rerunning.
# Rscript verification/external/iterations/mm9_block/measure_first.R
source("shared/precision.R")
path <- "verification/external/iterations/mm9_block"
tab <- read.delim("45_acquisition/tables/TAB_files.tsv")
mm9 <- c(chr3=68280449L,chr11=40311099L)
records <- list()
for (chr in names(mm9)) {
  previous <- readRDS(file.path(path,paste0(chr,".rds")))
  point <- previous$reciprocal$mm10[previous$reciprocal$mm9==mm9[chr]]
  at <- match(point,previous$mm10)
  gu <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  for (id in colnames(gu$milli)) records[[length(records)+1L]] <-
    data.frame(chr,mm9=mm9[chr],mm10=point,name=id,measurement="Gu_thousandths",before=gu$milli[at,id])
  for (id in tab$gsm) {
    x <- readRDS(file.path("45_acquisition/tab",id,paste0(chr,".rds")))
    records[[length(records)+1L]] <- data.frame(chr,mm9=unname(mm9[chr]),mm10=point,name=id,
       measurement=c("He_modified","He_depth"),before=as.numeric(x[at, ]))
  }
}
observations <- do.call(rbind,records)
print(observations)
write_precise(observations,file.path(path,"before.tsv"))
