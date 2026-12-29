# 65_methylation_context/section_65m09_coverage_matching.R
# How much of the call distribution can coverage and baseline modification explain?
# Unit    One tested autosomal annotation row, preserving repeated rows.
# Inputs  65m08 per_feature.rds and 65m01 BED probabilities.
# Outputs 65_methylation_context/tables/{observed_expected,stratified_by_information,
#         information_limits,lab_deciles,lab_expected}.tsv and expectation_*.rds.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m09_coverage_matching.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/call_expectations.R")
features <- readRDS(file.path(tables,"per_feature.rds"))
tested <- readRDS(file.path(tables,"tested.rds"))
clip <- c(.5,99.5)

# 1. Pool contexts, not modifications. Among autosomal 5mCG rows
# compare observed calls to a coverage-only expectation. Add a spline
# for control percentage clipped at the two half-point limits.
mc <- features %>% filter(mark=="mc")
baseline <- pmin(clip[2],pmax(clip[1],mc$ctrl))
first <- expected_calls(mc$logN,mc$lab_call)
second <- expected_calls(mc$logN,mc$lab_call,baseline)
print(data.frame(mc[c("context","row","ctrl","lab_call")][1:5,],
      coverage=first$probability[1:5],both=second$probability[1:5]))
print(mc %>% mutate(information=first$probability,with_control=second$probability) %>%
  group_by(context) %>% summarise(observed=sum(lab_call),info=sum(information),both=sum(with_control)))

# 2. In each outcome and modification, sum predicted probabilities
# within annotation context after fitting one model without a context term.
fits <- summaries <- bins <- limits <- list()
for (chem in marks) {
  d <- features[features$mark==chem,]
  decile <- information_decile(d$logN,zero_based=TRUE)
  d$decile <- decile$id
  limits[[chem]] <- data.frame(source=chem,prob=(0:10)/10,logN=decile$limits)
  bins[[chem]] <- d %>% group_by(mark,decile,context) %>% summarise(n=n(),logN_median=median(logN),
        lab_pct=100*mean(lab_call),pool_pct=100*mean(pool_call),edgeR_pct=100*mean(edgeR_call),
        absdelta_median=median(abs(delta)),.groups="drop")
  for (outcome in c("lab_call","pool_call")) for (spec in c("info","info+baseline")) {
    control <- if (spec=="info") NULL else pmin(clip[2],pmax(clip[1],d$ctrl))
    model <- expected_calls(d$logN,d[[outcome]],control)
    label <- paste(chem,outcome,sub("+","_",spec,fixed=TRUE),sep="_")
    fits[[label]] <- model
    summaries[[label]] <- d %>% mutate(call=.data[[outcome]],expected=model$probability) %>%
      group_by(context) %>% summarise(mark=chem,outcome=outcome,model=spec,n=n(),
        observed=sum(call),expected=sum(expected),o_over_e=observed/expected,.groups="drop")
    cat(label,"rank",model$rank,"iterations",model$iterations,"\n")
  }
}
strata <- bind_rows(bins)
print(strata %>% filter(mark=="mc",decile %in% c(5,7,8,9),context %in% contexts[1:3]))
write_precise(strata,file.path(tables,"stratified_by_information.tsv"))
write_precise(bind_rows(summaries),file.path(tables,"observed_expected.tsv"))

# 3. Repeat using BED-reported CpGs × mean coverage. This is on a
# per-pool scale. It comes from the earlier release, uses unclipped
# control fractions and labels deciles 1–10 instead of 0–9.
lab <- bind_rows(lapply(contexts,function(ctx) {
  rows <- tested[[ctx]]
  rows <- rows[rows$Chromosome %in% autosomes,]
  data.frame(context=context_label(ctx),row=rows$row,
    info=rows$num_contexts*rows$mean_coverage,mean_mod_group_1=rows$mc_ctrl,
    sig_auto=rows$mc_qauto<.05)
}))
lab$linfo <- log10(lab$info)
assigned <- information_decile(lab$linfo)
lab$dec <- assigned$id
limits$lab <- data.frame(source="lab",prob=(0:10)/10,logN=assigned$limits)
lab_deciles <- lab %>% group_by(dec,context) %>% summarise(size=n(),mean=100*mean(sig_auto),.groups="drop")
lab_models <- list()
for (name in c("info","baseline")) {
  id <- paste0("v1_",name)
  control <- if(name=="baseline") lab$mean_mod_group_1 else NULL
  fit <- expected_calls(lab$linfo,as.integer(lab$sig_auto),control)
  fits[[id]] <- fit
  lab_models[[id]] <- lab %>% mutate(prediction=fit$probability) %>%
    group_by(context) %>% summarise(spec=name,obs=sum(sig_auto),exp=sum(prediction),ratio=obs/exp,.groups="drop")
}
print(bind_rows(lab_models))
write_precise(lab_deciles,file.path(tables,"lab_deciles.tsv"))
write_precise(bind_rows(limits),file.path(tables,"information_limits.tsv"))
write_precise(bind_rows(lab_models),file.path(tables,"lab_expected.tsv"))
saveRDS(lab,file.path(tables,"expectation_laboratory.rds"))
saveRDS(fits,file.path(tables,"expectation_models.rds"))
cat("Saved all ten pooled fitted probability vectors and decile limits in",tables,"\n")
