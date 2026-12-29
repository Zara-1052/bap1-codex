# 47_progression/section_47r_control_levels.R
# Does external acetylation help after accounting for both control ages?
# Unit: withheld gene and adult test batch.
# Inputs: 47l or 47l2 gene exchange, 47o DNA and independent rankings.
# Outputs: conditional_{scores,increments,predictions}.tsv.gz and
# conditional.rds under 47_progression/tables or rank_ties.
# Working directory: research/R
# Rscript 47_progression/section_47r_control_levels.R

suppressPackageStartupMessages(library(dplyr))
source("47_progression/held_genes.R")
source("shared/decimal_input.R")
source("shared/precision.R")
measurements <- "47_progression/tables"
tables <- Sys.getenv("BAP1_ACTIVITY_TABLES",measurements)
genes <- tsv_decimal(file.path(tables,"switch_genes.tsv.gz"))
validation <- tsv_decimal(file.path(measurements,"signal_validation.tsv.gz"),
                 c("id","P20","P21ratio","P21input","P7ratio","P20inner","P20tss"))
dna <- readRDS(file.path(measurements,"matched_dna.rds"))
data.table::setDTthreads(2L)
genes <- inner_join(genes,validation,by="id",relationship="one-to-one")
stopifnot(identical(genes$id,dna$id),all(is.finite(as.matrix(validation[-1]))))

# 1. Hold one adult batch out of feature construction. Do this within
# genotype, averaging a male and a female pool in each batch.
for (batch in 1:2) {
  for (mark in c("mc","hmc")) {
    code <- if (mark=="mc") "M" else "H"
    y <- dna$measurements[[mark]]
    ctrl <- rowMeans(y[,c(8,10)+batch])
    mutant <- rowMeans(y[,c(12,14)+batch])
    genes[[paste0("ctrl",batch,"_",code)]] <- ctrl
    genes[[paste0("change",batch,"_",code)]] <- mutant-ctrl
  }
}
stopifnot(all(abs((genes$change1_M+genes$change2_M)/2-genes$adult_mc_common)<1e-6),
          all(abs((genes$change1_H+genes$change2_H)/2-genes$adult_hmc_common)<1e-6))
print(genes %>% filter(name=="Xkr4") %>% dplyr::select(id,ctrl1_M,ctrl2_M,change1_M,change2_M,adult_mc_common))

# 2. First fit without an adult control measurement. Then add the
# adult levels of both measured forms from the training batch only.
# Each model withholds an entire chromosome from coefficient fitting.
baseline <- c("log_length","density","P12_mean_coverage","P12_mc_mean","P12_hmc_mean",
              "P12_mc_common","P12_hmc_common")
predictors <- function(batch) {
  both <- c(baseline,paste0("ctrl",batch,c("_M","_H")))
  histone <- c(baseline,"P12_ac","P12_ub","P12_me3")
  list(early=baseline,early_P20=c(baseline,"P20"),early_P21=c(baseline,"P21ratio"),
       both_ages=both,ages_P20=c(both,"P20"),ages_P21=c(both,"P21ratio"),
       ages_input=c(both,"P21input"),ages_P7=c(both,"P7ratio"),
       ages_second=c(both,"P7ratio","P21ratio"),ages_span=c(both,"P20inner","P20tss"),
       ages_normal=c(both,"d4","d8","P20","P21ratio","wt_brd"),early_chrom=histone,
       early_chrom_P20=c(histone,"P20"))
}
contrasts <- data.frame(start=c("early","early","early_chrom","early_P20",rep("both_ages",5)),
     full=c("early_P20","early_P21","early_chrom_P20","ages_P20","ages_P20","ages_P21",
            "ages_input","ages_P7","ages_normal"))
sets <- with(genes,list(selected=early_class,unselected=!P12_both,all=!is.na(id)))
batch_effect <- function(x,batch) {
  values <- as.matrix(x[paste0("change",batch,c("_M","_H"))])
  cbind(mc=values[,1],hmc=values[,2],total=rowSums(values))
}

# 3. Fit and score against separate batches. Retain all fitted models
# and summarize held-out predictions in the screened genes.
estimates <- gains <- fits <- list()
for (panel in names(sets)) {
  x <- genes[sets[[panel]],]
  local <- x[c("id","chrom")]
  for (batch in 1:2) {
    y <- batch_effect(x,batch)
    target <- batch_effect(x,3-batch)
    models <- predictors(batch)
    predictions <- list()
    key <- data.frame(panel,test_batch=3-batch,n=nrow(x))
    for (model in names(models)) {
      fields <- models[[model]]
      fit <- held_predictions(x[fields],y,x$chrom)
      rownames(fit$pred) <- x$id
      predictions[[model]] <- fit$pred
      fits[[paste(panel,batch,model)]] <- fit
      for (mark in colnames(y)) {
        score <- prediction_scores(target[,mark],fit$pred[,mark])
        label <- paste(panel,batch,model,mark)
        estimates[[label]] <- data.frame(key,model,columns=paste(fields,collapse=","),
                                          target=mark,score[c("q2","rho")])
        if (model %in% c("early","early_P20","both_ages","ages_P20")) {
          prefix <- paste0("B",3-batch,"_",mark,"_")
          local[[paste0(prefix,model)]] <- fit$pred[,mark]
          local[[paste0(prefix,"observed")]] <- target[,mark]
        }
      }
    }
    # 4. A positive gain reduces held-out squared error. Count the
    # chromosomes where the same ordering holds separately.
    for (j in seq_len(nrow(contrasts))) {
      start <- contrasts$start[j]
      full <- contrasts$full[j]
      change <- (target-predictions[[start]])^2-(target-predictions[[full]])^2
      gain <- colMeans(change)/colMeans(sweep(target,2,colMeans(target))^2)
      positive <- colSums(rowsum(change,x$chrom)>0)
      gains[[paste(panel,batch,j)]] <- data.frame(key,start,full,target=colnames(y),
                                       q2_gain=gain,positive,row.names=NULL)
    }
  }
  if (panel=="selected") saved <- local
}
scores <- bind_rows(estimates)
increments <- bind_rows(gains)
print(increments %>% filter(panel=="selected",start=="both_ages") %>%
      group_by(full,target) %>% summarise(gain=mean(q2_gain),least_support=min(positive),.groups="drop"))
saveRDS(fits,file.path(tables,"conditional.rds"))
write_precise(scores,file.path(tables,"conditional_scores.tsv.gz"),10)
write_precise(increments,file.path(tables,"conditional_increments.tsv.gz"),10)
write_precise(saved,file.path(tables,"conditional_predictions.tsv.gz"),10)
cat("Batch- and chromosome-held-out comparisons in",tables,"\n")
