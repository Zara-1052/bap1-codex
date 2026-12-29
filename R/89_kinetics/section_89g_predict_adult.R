# 89_kinetics/section_89g_predict_adult.R
# Can a time fraction learned on other chromosomes predict the adult mutant?
# Unit is a DNA assignment, held-out sex, chromosome set and window stratum.
# Inputs are 89a chromosome sums and counts and 45b pool roles.
# Outputs in 89_kinetics/tables are chromosome_folds, prediction_inputs,
# training, ineligible and heldout_predictions TSVs.
# Working directory is research/R
# Rscript 89_kinetics/section_89g_predict_adult.R

suppressPackageStartupMessages(library(dplyr))
source("89_kinetics/compare_composition.R")
source("shared/precision.R")
tables <- "89_kinetics/tables"
sums <- data.table::fread(file.path(tables,"composition_chrom.tsv.gz"),data.table=FALSE)
counts <- data.table::fread(file.path(tables,"window_counts.tsv.gz"),data.table=FALSE)
roles <- read.delim("45_acquisition/tables/age_roles.tsv")
strata <- c("at_least_20","at_least_10","at_least_30","no_ub_ring","ac_down","ac_up","ac_middle",
            "atac_call_down","k4_and_ring","k4_without_ring","ring_without_k4","neither","distal",
            "h_up","h_down","h_stable","band_20","band_25","band_30","band_35","band_40")
minimum_windows <- 50L
folds <- data.frame(chrom=paste0("chr",1:19),fold=(0:18) %% 5L)
assignment <- c("early","late","test","fold")
write_precise(folds,file.path(tables,"chromosome_folds.tsv"))

# 1. Split the chromosomes in numerical order. For a female target on
# chromosomes 1, 6, 11 and 16, learn progress from males on the other
# 15 chromosomes. Screening controls remain outside the evaluation pools.
eval_pools <- roles %>%
  filter(role=="evaluation") %>%
  transmute(early,late,offset,sample_id,sex=if_else(sex=="female","F","M"),
            stage=paste(stage,if_else(condition=="control","ctrl","mut"),sep="_"))
panels <- counts %>%
  filter(selection %in% strata) %>%
  inner_join(folds,by="chrom",relationship="many-to-one") %>%
  inner_join(eval_pools,by=c("early","late"),relationship="many-to-many")
key <- c("chrom","early","late","direction","selection","offset","n")
inputs <- left_join(panels,select(sums,all_of(key),mc,hmc),by=key,relationship="one-to-one") %>%
  mutate(mc=if_else(n==0,0,mc),hmc=if_else(n==0,0,hmc))
stopifnot(!anyNA(inputs))
print(folds)
print(filter(eval_pools,early==1,late==1))

# 2. Aggregate the DNA sums within the chosen chromosomes. Every window
# has the same weight. The two training directions always use a 20-point
# screen, even if a different threshold defines the target.
training_rows <- lapply(0:4,function(k) {
  inputs %>% filter(fold!=k,selection=="at_least_20") %>%
    mutate(test=if_else(sex=="F","M","F"),fold=k,role="training")
})
sets <- bind_rows(bind_rows(training_rows),mutate(inputs,test=sex,role="target"))
measurements <- sets %>%
  group_by(early,late,test,fold,role,direction,selection,sex,stage,offset,sample_id) %>%
  summarise(M=sum(mc)/sum(n),H=sum(hmc)/sum(n),U=100-M-H,n=sum(n),.groups="drop")
stopifnot(all((measurements$sex==measurements$test)==(measurements$role=="target")))
write_precise(measurements,file.path(tables,"prediction_inputs.tsv.gz"))
print(measurements %>% filter(early==1,late==1,test=="F",fold==0,
                             direction=="loss",selection=="at_least_20") %>%
        select(role,sample_id,stage,n,M,H))

# 3. Training sees its own adult mutant total. Keep both the linear ratio
# and the two-step time. A target can borrow the opposite direction's
# estimates to test whether gain and loss share the same time fraction.
train <- filter(measurements,role=="training")
calibrate <- function(x) {
  stopifnot(n_distinct(x$n)==1,x$n[1]>0)
  fit <- compare_paths(endpoint_matrix(x),x$direction[1])
  if (fit$status!="fitted") {
    print(x)
    stop("Training set did not determine time")
  }
  c(as.list(x[1,c(assignment,"direction","n")]),fit)
}
training <- train %>%
  group_by(across(all_of(c(assignment,"direction")))) %>%
  group_split() %>% lapply(calibrate) %>% bind_rows()
write_precise(training,file.path(tables,"training.tsv"))
fractions <- training %>%
  select(all_of(assignment),trained=direction,t=progress,frac=progress_linear)
print(filter(fractions,early==1,late==1,test=="F",fold==0))

# 4. The target contributes its own controls and P12 mutant. First
# project both paths, then reveal the measured adult mutant for scoring.
predict_adult <- function(control_start,control_end,mutant_start,path,training) {
  model <- fit_steps(control_start,control_end,path)
  if(model$status!="fitted") return(list(status=model$status))
  change <- control_end-control_start
  step <- predict_steps(model,mutant_start,training$t)
  line <- sweep(outer(training$frac,change),2,mutant_start,"+")
  list(status="fitted",model=model,step=step,line=line,change=change)
}
targets <- filter(measurements,role=="target")
test_keys <- c(assignment,"direction","selection","n")
one_target <- function(x) {
  header <- x[1,test_keys]
  stopifnot(n_distinct(x$n)==1)
  if (x$n[1]<minimum_windows) return(list(skip=mutate(header,reason="too few")))
  trained <- semi_join(fractions,header,by=assignment)
  stopifnot(nrow(trained)==2,setequal(trained$trained,c("gain","loss")))
  states <- endpoint_matrix(x)
  mutant <- states["P12_mut", ]
  fit <- predict_adult(states["P12_ctrl", ],states["adult_ctrl", ],mutant,x$direction[1],trained)
  if(fit$status!="fitted") return(list(skip=mutate(header,reason=fit$status)))
  observed <- states["adult_mut", ]
  scored <- bind_cols(header[rep(1,2), ],select(trained,trained,t,frac))
  # M+H is the typed total in this test. Do not include unresolved calls.
  for(metric in c("t","h","m")) {
    fields <- switch(metric,t=c("M","H"),h="H",m="M")
    prediction <- rowSums(fit$step[,fields,drop=FALSE])
    linear <- rowSums(fit$line[,fields,drop=FALSE])
    value <- sum(observed[fields])
    scores <- data.frame(observed=value,stage=sum(mutant[fields]),wt_change=sum(fit$change[fields]),
         predicted=prediction,linear=linear,error=value-prediction,linear_error=value-linear)
    scored[paste(metric,names(scores),sep="_")] <- scores
  }
  coefficients <- mutate(header,first=fit$model$first,second=fit$model$second)
  list(scores=scored,coefficients=coefficients)
}
example <- filter(targets,early==1,late==1,test=="F",fold==0,
                  direction=="loss",selection=="at_least_20")
print(one_target(example)$scores %>% select(trained,t,frac,h_observed,h_predicted,h_linear,h_error))
assessments <- targets %>%
  group_by(across(all_of(setdiff(test_keys,"n")))) %>%
  group_split() %>% lapply(one_target)
predictions <- bind_rows(lapply(assessments,"[[","scores"))
skipped <- bind_rows(lapply(assessments,"[[","skip"))
fitted <- bind_rows(lapply(assessments,"[[","coefficients"))
stopifnot(nrow(skipped)+nrow(fitted)==length(assessments),nrow(predictions)==2*nrow(fitted))
print(count(skipped,direction,selection,reason))
write_precise(fitted,file.path(tables,"target_rates.tsv"))
write_precise(skipped,file.path(tables,"ineligible.tsv"))
write_precise(predictions,file.path(tables,"heldout_predictions.tsv.gz"))
cat(nrow(predictions),"predictions and",nrow(skipped),"skipped targets in",tables,"\n")
