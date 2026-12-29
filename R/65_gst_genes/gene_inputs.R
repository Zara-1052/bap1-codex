# 65_gst_genes/gene_inputs.R
# Adult vM25 DNA, the February recombinant GST run and laboratory tables.
# Gene tests in 65gg retain the original q family, even when we change
# the coordinate used to intersect a peak with an already tested region.
source("65_methylation_panels/panel_inputs.R")
source("65_gst_runs/input_tables.R")
source("63_chromatin_identity/retention.R")
gene_out <- gene_tables
dir.create(gene_out,recursive=TRUE,showWarnings=FALSE)
downstream <- dirname(modality)
query_genes <- function(file) read_gst(file,gene_out)
read_lab <- function(file) read.delim(file.path(lab_tables,file),quote="",check.names=FALSE,
                                      comment.char="",na.strings=c("","NA","NaN","nan"))
dmr_key <- c("chr","start","end","gene")
read_gene_tests <- function(mark) {
  d <- read_bed(bed_file("genes",mark))
  names(d)[match(c("Chromosome","Start","End","Name"),names(d))] <- dmr_key
  d$chr <- paste0("chr",d$chr)
  stopifnot(all(abs(d$mean_mod_group_2-d$mean_mod_group_1-d$mod_difference)<1e-10))
  d$direction <- with(d,ifelse(dmr_qvalue<threshold & mod_difference>0,"hyper",
                   ifelse(dmr_qvalue<threshold & mod_difference<0,"hypo","below_threshold")))
  d
}
# Retain the input order within equal adjusted probabilities.
representative <- function(x,by="gene") {
  y <- x[order(x$dmr_qvalue,method="radix"),]
  y[!duplicated(y[by]),]
}

# Margins are fixed. The conditional point estimate matches the mean
# of the noncentral hypergeometric distribution to the observed count.
# The interval inverts its two 2.5% tails, as in 63d and 67p9.
gst_odds <- function(a,b,c,d) {
  ci <- retained_odds(a,b,c,d,conditional=TRUE)
  result <- fisher.test(matrix(c(a,b,c,d),2,byrow=TRUE),conf.int=FALSE)
  data.frame(OR=ci[1],CI_low=ci[2],CI_high=ci[3],fisher_p=result$p.value,row.names=NULL)
}
