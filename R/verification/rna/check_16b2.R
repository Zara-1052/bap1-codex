# From research/R in cleave run   Rscript verification/rna/check_16b2.R
# Check source identities and the public spot parser on real paired sequence,
# with explicit simulated SRA suffixes. This is not external alignment evidence.
source("16_external_rna/paired_spots.R")
sources <- read.delim("../investigations/perturbation_rna/results/input_checksums.tsv")
sources$path[sources$source == "Body SAF"] <- "16_external_rna/body_annotation/gene_body.saf"
sources$path[sources$source == "Pilot exon SAF"] <- "16_external_rna/body_annotation/exon_union.saf"
sources$path[sources$source == "Parent exact intronic SAF"] <- "17_introns/tables/intron.saf"
sources$observed <- vapply(sources$path,function(f) digest::digest(file = f,algo = "sha256"),character(1))
sources$observed_size <- file.size(sources$path)
write.table(sources,"verification/rna/16b2_sources.tsv",quote = FALSE,row.names = FALSE,sep = "\t")
stopifnot(all(sources$observed == sources$sha256),all(sources$observed_size == sources$size))
cat(nrow(sources),"identities match. Original intron counter checked only as a historical file.\n")
paths <- paste0("/data2/rs_256/rnaseq/mouse/fastqs/RNAseqLateCtrl1_",1:2,".fastq.gz")
sample_qc <- first_pairs(paths)
print(sample_qc)
mates <- lapply(paths,function(path) {
  f <- gzfile(path,"rt")
  on.exit(close(f))
  x <- readLines(f,40000L)
  i <- seq(1L,length(x),4L)
  x[i] <- sub(" .*","",x[i])
  x[i+2L] <- "+"
  x
})
for (separator in c(".","/")) {
  lines <- as.vector(rbind(matrix(mates[[1]],nrow = 4),matrix(mates[[2]],nrow = 4)))
  i <- seq(1L,length(lines),4L)
  lines[i] <- paste0(lines[i],separator,rep(1:2,10000L)," metadata")
  pair <- split_public_spots(lines,1L)
  stopifnot(identical(pair,mates))
  for (m in 1:2) {
    scores <- utf8ToInt(paste(mates[[m]][seq(4L,40000L,4L)],collapse = ""))
    stopifnot(sample_qc$Q30[m] == sum(scores-33L >= 30L)/length(scores))
  }
  stopifnot(inherits(try(split_public_spots(lines,2L),silent = TRUE),"try-error"),
            inherits(try(split_public_spots(lines[-80000L],1L),silent = TRUE),"try-error"))
}
cat("Both suffix styles and 10,000-pair Q30 fractions verified on adult records.\n")
