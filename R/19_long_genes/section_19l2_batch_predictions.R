# 19_long_genes/section_19l2_batch_predictions.R
# Does normal chromatin predict DNA change beyond a separate batch's baseline?
# Unit    One long gene and held-out chromosome, comparing both DNA batches
# Inputs  19l baseline_inputs.rds and 19j prediction and evaluation definitions
# Outputs 19_long_genes/tables/lab100_{complete,independent_CG}_baseline*
# From research/R in mariner_env run   Rscript 19_long_genes/section_19l2_batch_predictions.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/forecast_models.R")
source("16_external_rna/gene_adjustment.R")
out <- "19_long_genes/tables"
data <- readRDS(file.path(out,"baseline_inputs.rds"))
reference <- c("log_length","density","common_fraction","d4_signal","d8_signal","d14_signal","wt_brd_signal",
   "normal_ex","P14_ex","P7_ex","adult_GC_defined_specificity","d8_enh","d14_enh","d14_gene","d8_gene","enh_touch")
comparisons <- list(c("affine","quadratic"),c("quadratic","levels_ac"),c("levels_seq","levels_seq_ac"),
  c("levels_seq","levels_reference"),c("levels_reference","levels_plus_response"),
  c("ref_DNA","normal"),c("levels_ref_DNA","levels_reference"))

# 19l2.1  Regress after centering on the training genes
# Centering supplies an intercept without penalization. For the nonlinear
# benchmark, use the same four-target Extra Trees definition as in 19j.
linear_prediction <- function(x,y,chrom) {
  predicted <- matrix(NA_real_,nrow(y),ncol(y))
  for (chr in autosomes) {
    test <- chrom == chr
    mx <- colMeans(x[!test, ,drop = FALSE])
    my <- colMeans(y[!test, ,drop = FALSE])
    centered <- sweep(x,2,mx,"-")
    beta <- least_squares(centered[!test, ,drop = FALSE],sweep(y[!test, ],2,my,"-"))
    predicted[test, ] <- sweep(centered[test, ,drop = FALSE] %*% beta,2,my,"+")
  }
  predicted
}
for (label in c("independent_CG","complete")) {
  d <- data
  fields <- reference
  if (label == "independent_CG") {
    d <- filter(d,is.finite(h_ref),is.finite(m_ref))
    fields <- c(fields,"h_ref","m_ref")
  }
  stopifnot(all(complete.cases(d[fields])),all(d$panel == "other"))
  estimates <- gains <- predictions <- list()
  for (batch in 1:2) {
    # 19l2.2  The baseline comes from controls in the opposite batch
    # Include the two linear terms in every quadratic model, both squares
    # and the product. The response measurements are contemporaneous.
    y <- as.matrix(d[paste0("b",batch,"_response_",outcomes)])
    base <- as.matrix(d[paste0("b",3-batch,"_wt_",c("mc","hmc"))])
    second <- cbind(base,base[,1]^2,base[,1]*base[,2],base[,2]^2)
    seq <- as.matrix(d[c("log_length","density","common_fraction")])
    ref <- as.matrix(d[fields])
    ac <- d$d14_signal
    response <- as.matrix(d[c("adult_exons_diff","adult_ac_diff","adult_PC1_diff","adult_ub_diff")])
    terms <- list(normal = ref,affine = base,quadratic = second,levels_ac = cbind(second,ac),
      levels_seq = cbind(second,seq),levels_seq_ac = cbind(second,seq,ac),
      levels_reference = cbind(second,ref),levels_plus_response = cbind(second,ref,response))
    if (label == "independent_CG") {
      terms$ref_DNA <- as.matrix(d[c("h_ref","m_ref")])
      terms$levels_ref_DNA <- cbind(second,terms$ref_DNA)
    }
    methods <- list(linear = names(terms))
    if (label == "complete") methods$nonlinear <- c("affine","levels_seq","levels_seq_ac",
                                                    "levels_reference","levels_plus_response")
    records <- data.frame(gid = d$gid,chrom = d$chrom,batch)
    for (method in names(methods)) {
      values <- list()
      for (model in methods[[method]]) {
        x <- terms[[model]]
        prediction <- if (method == "linear") linear_prediction(x,y,d$chrom) else
          predict_by_chromosome(x,y,d$chrom,"trees")
        values[[model]] <- prediction
        records[paste(method,model,outcomes,sep = "_")] <- as.data.frame(prediction)
        residual <- y-prediction
        estimates[[length(estimates)+1L]] <- data.frame(label,batch,method,model,metric = outcomes,n = nrow(d),
          q2 = 1-colMeans(residual^2)/population_variance(y),rho = diag(cor(y,prediction,method = "spearman")),
          remaining_ac = as.numeric(cor(residual,ac,method = "spearman")),
          remaining_RNA = as.numeric(cor(residual,d$adult_exons_diff,method = "spearman")),row.names = NULL)
        cat(format(Sys.time(),tz = "UTC"),label,batch,method,model,"\n")
      }
      # 19l2.3  Compare matched predictions before and after adding a term
      for (pair in comparisons) {
        if (!all(pair %in% names(values))) next
        gain <- prediction_gain(values[[pair[1]]],values[[pair[2]]],y,d$chrom)
        gains[[length(gains)+1L]] <- data.frame(label,batch,method,base = pair[1],full = pair[2],metric = outcomes,
          n = nrow(d),gain = gain$overall,lo = gain$overall-gain$half,hi = gain$overall+gain$half,
          positive = colSums(gain$by_chrom > 0),row.names = NULL)
      }
    }
    records[paste0("measured_",outcomes)] <- as.data.frame(y)
    predictions[[batch]] <- records
  }
  prefix <- file.path(out,paste0("lab100_",label,"_baseline"))
  write_long(bind_rows(estimates),paste0(prefix,".tsv"))
  write_long(bind_rows(gains),paste0(prefix,"_gain.tsv"))
  write_long(bind_rows(predictions),paste0(prefix,"_prediction.tsv.gz"),digits = 9L)
}
