# 29_k36_context/forecast_terms.R
# Hold the denominator and prediction targets fixed throughout.
# A model containing mutant responses describes contemporaneous
# information. Only the independent tissue, sequence and control
# families can be read as potential baseline predictors.
source("29_coding/block_measurements.R")
source("29_polycomb/regularized_fit.R")
context_root <- "29_k36_context/tables"
forecast_root <- file.path(context_root,"prediction")
stages <- c("normal","ub")
autosomes <- paste0("chr",1:19)
event_names <- c("new_site","gain","loss","above","below","uncertain","untested")
public_marks <- c("H3K27ac","H3K36me2","H3K36me3","H3K9me3","H3K27me3")
rank_columns <- paste(rep(c("P7","P21"),each=5L),public_marks,"adj",sep="_")

# Combine predictors in the order used for each nested comparison.
families <- function() {
  sequence <- c("gc","lnref","lntss","lntss_coding","protein_body","cgi","hidden","masked_sq")
  normal <- c("normal_P12","normal_P94")
  control <- c("ub_base","ac_base","k36_base","me1_base","atac_c","ring_c","z_c","pc_c",
          "initial_rna","window_ctrl","early_control","e_ub_c","e_ac_c","e_pc_c")
  reference <- c(sequence,rank_columns,normal)
  combined <- c(reference,control)
  ub_ac <- c(combined,"ub_response","ac_response")
  p <- "early_change"
  k <- "k36_response"
  m <- "me1_response"
  list(sequence=sequence,normal_me1=c(sequence,normal),granule=c(sequence,rank_columns),
       normal=reference,control=c(sequence,control),no_normal_me1=c(sequence,rank_columns,control),
       combined=combined,ub_ac=ub_ac,ub_ac_early=c(ub_ac,p),ub_ac_k36=c(ub_ac,k),
       ub_ac_me1=c(ub_ac,m),ub_ac_both=c(ub_ac,m,k),early_k36=c(ub_ac,p,k),early_me1=c(ub_ac,p,m),
       complete=c(ub_ac,p,k,m),two_responses=c(p,k),P12=p,K36me2=k,K27me1=m)
}
extensions <- function() {
  data.table(base=c("sequence","sequence","granule","normal","control","no_normal_me1",
          "combined",rep("ub_ac",4L),rep("ub_ac_early",3L),"early_k36","early_me1",
          "ub_ac_both","K36me2","P12","two_responses"),
      extended=c("normal_me1","granule","normal",rep("combined",3L),"ub_ac","ub_ac_early",
            "ub_ac_k36","ub_ac_me1","ub_ac_both","early_k36","early_me1",
            rep("complete",4L),"two_responses","two_responses","complete"))
}
# Each split contains the same replicate indices for the two genotypes.
# Sum in double precision in sample order to preserve ties.
training_pairs <- list(all=1:4,A=1:2,B=3:4)
test_sets <- c(all="all",A="B",B="A")
average <- function(x) Reduce("+",lapply(seq_len(ncol(x)),function(i)x[,i]))/ncol(x)
targets <- function(y,set) {
  i <- training_pairs[[set]]
  ctrl <- average(y[,1L,i])
  mut <- average(y[,2L,i])
  cbind(mutant=mut,difference=mut-ctrl)
}
