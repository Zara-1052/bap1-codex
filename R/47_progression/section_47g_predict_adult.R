# 47_progression/section_47g_predict_adult.R
# Can normal maturation predict the adult difference at a new chromosome
# and in a different set of adult DNA pools? What does P12 add?
# Unit: a genomic region withheld with its entire chromosome.
# Inputs: 47d measurements. Outputs: 47_progression/tables/test_*.tsv.gz,
# *_holdout.tsv.gz and holdout_*.tsv. Working directory: research/R
# Rscript 47_progression/section_47g_predict_adult.R

suppressPackageStartupMessages(library(dplyr))
source("47_progression/measurements.R")
source("47_progression/holdout.R")
source("shared/precision.R")
folder <- "47_progression/measurements"
tables <- "47_progression/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
autosomes <- paste0("chr",1:19)
halves <- age_halves()
panels <- c("grid","genes","long","genes_single","genes_100","genes_short","ub_gain","ring_gain")
first <- c("long","genes","grid","ub","ring")
quantities <- c("mc","hmc","total","share")
save_models <- c("maturation","joint_independent","chemistry","chemistry_dev","chemistry_plus")

# 1. Hold out chromosome 9 and adult batch 2. Train on batch 1.
# Use a different P12 control half for the age effect D and the early
# mutant effect g_sep. Predict each adult difference in percentage points.
long <- readRDS(file.path(folder,"long.rds"))
share <- get_dna(long,"long","share")
weights <- prediction_halves(halves,train=1,split=0)
example <- prediction_data(share$value,share$companion,weights)
test <- share$regions$chrom=="chr9"
fit <- lm(train~D+g_sep,data=as.data.frame(example[!test,]))
predicted <- predict(fit,newdata=as.data.frame(example[test,]))
comparison <- data.frame(share$regions[test,c("id","name")],example[test,c("D","g_sep","target")],predicted)
print(coef(fit))
print(head(comparison))
write_precise(comparison,file.path(tables,"long_chr9.tsv"))

# 2. D is control adult minus P12, A and Y its adult and young
# levels. A2 and D2 come from the companion measurement in get_dna().
# The joint model shares P12 controls. Its independent version splits
# those controls. Only through_zero constrains the fitted intercept.
models <- list(maturation="D",through_zero="D",earlier="g",joint=c("D","g"),
  joint_independent=c("D","g_sep"),level="A",young="Y",both_levels=c("A","Y"),
  both_plus=c("A","Y","g_sep"),chemistry=c("A","A2"),
  chemistry_quadratic=c("A","A2","A_sq","A2_sq","AA2"),
  chemistry_dev=c("A","A2","D","D2"),chemistry_plus=c("A","A2","D","D2","g_sep","g2_sep"),
  chemistry_plus_no_dev=c("A","A2","g_sep","g2_sep"),sum_and_share_dev=c("D","D2"),
  preexisting=c("g_sep","g2_sep"))
comparisons <- data.frame(
  old=c("maturation","joint","level","both_levels","chemistry","chemistry_dev",
        "chemistry_plus_no_dev","sum_and_share_dev","level","chemistry"),
  new=c("joint_independent","joint_independent","both_levels","both_plus","chemistry_dev",
        "chemistry_plus","chemistry_plus","chemistry_dev","maturation","joint_independent"))

# 3. Score each of the 16 P12 partitions separately. Each batch uses
# the same held-out y for all 16 tests. The saved per-gene predictions
# average across partitions only after scoring.
withhold_batches <- function(data,panel,metric) {
  x <- get_dna(data,panel,metric)
  chromosome <- factor(x$regions$chrom,levels=autosomes)
  ids <- split(seq_len(nrow(x$value)),chromosome)
  stopifnot(sum(lengths(ids)>0)>=15, !anyNA(chromosome))
  keep <- panel %in% c("genes","long","grid") && metric %in% c("share","total","hmc")
  predictions <- x$regions[c("id","chrom")]
  tests <- list()
  for (train in 1:2) {
    sum_predictions <- matrix(0,nrow(x$value),length(save_models),dimnames=list(NULL,save_models))
    for (partition in 0:15) {
      halves_used <- prediction_halves(halves,train,partition)
      values <- prediction_data(x$value,x$companion,halves_used)
      scores <- evaluate_predictions(values,ids,models,comparisons,partition)
      key <- data.frame(panel,metric,test_batch=3L-train,early_split=partition,n=nrow(values))
      tests[[paste(train,partition)]] <- lapply(scores$scores,function(tab) data.frame(key,tab))
      if (keep) {
        if (partition==0) observed <- values[,"target"]
        stopifnot(identical(observed,values[,"target"]))
        for (name in save_models)
          sum_predictions[,name] <- sum_predictions[,name]+scores$predictions[[name]]/16
      }
    }
    if (keep) {
      batch <- cbind(sum_predictions,observed)
      colnames(batch) <- paste0("B",3-train,"_",colnames(batch))
      predictions <- cbind(predictions,batch)
    }
  }
  if (keep) write_precise(predictions,file.path(tables,paste0(panel,"_",metric,"_holdout.tsv.gz")),7)
  cat(panel,metric,nrow(x$value),"regions scored in both test batches\n")
  tests
}

# 4. Keep all 32 tests for each model, including negative Q-squared.
# Exchange files used nine significant digits before the group average.
types <- c("accuracy","coefficients","controls","increments")
original_panel <- function(name) {
  data <- readRDS(file.path(folder,paste0(name,".rds")))
  selected <- intersect(names(data$populations),panels)
  sets <- list()
  for (panel in selected) for (metric in quantities)
    sets <- c(sets,withhold_batches(data,panel,metric))
  outputs <- setNames(lapply(types,function(type) bind_rows(lapply(sets,"[[",type))),types)
  saveRDS(outputs,file.path(tables,paste0("test_",name,".rds")))
  for (type in types)
    write_precise(outputs[[type]],file.path(tables,paste0("test_",name,"_",type,".tsv.gz")),9)
  TRUE
}
done <- parallel::mclapply(first,original_panel,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(done,isTRUE,TRUE)))

# 5. Group by adult batch, then average the split scores. A model
# which predicts the right pattern but misses the average shift can
# score better after centering, so keep both definitions of Q-squared.
for (type in types) {
  files <- file.path(tables,paste0("test_",first,"_",type,".tsv.gz"))
  scored <- bind_rows(lapply(files,function(path) data.table::fread(path,data.table=FALSE)))
  by <- c("panel","metric","test_batch",if (type=="increments") c("old","new") else "model",
          if (type=="coefficients") "feature")
  summary <- scored %>% dplyr::select(-early_split) %>% group_by(across(all_of(by))) %>%
    summarise(across(where(is.numeric),mean),splits=n(),.groups="drop")
  stopifnot(all(summary$splits==16))
  summary$splits <- NULL
  write_precise(summary,file.path(tables,paste0("holdout_",type,".tsv")),9)
  if (type=="accuracy") print(filter(summary,panel=="grid",metric %in% c("share","total"),
              model %in% c("maturation","joint_independent","chemistry_plus")) %>%
              dplyr::select(panel,metric,test_batch,model,n,q2,center_q2))
}
cat("All tests and averages in",tables,"\n")
