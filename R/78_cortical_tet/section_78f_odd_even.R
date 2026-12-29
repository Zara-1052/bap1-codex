# 78_cortical_tet/section_78f_odd_even.R
# Do the low and high training fifths separate other perturbations in held-out samples?
# Unit: a held-out animal or pool's mean over one selected probe fifth.
# Inputs: 78b panel and 78e long-gene membership. All processed arrays are used here.
# Outputs: 78_cortical_tet/{documented,historical}/cortex_transfer.tsv.gz,
# cortex_balance.tsv, original_selection.rds, original_samples.tsv,
# original_edges.tsv, original_strata.tsv.gz and original_intervals.tsv
# Working directory: research/R
# Rscript 78_cortical_tet/section_78f_odd_even.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/response_fifths.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
versions <- c("documented","historical")
baseline <- c("WT_h","WT_s","AC_h","AC_s")

# 1. In the first analysis array numbers, like the laboratory
# indices, alternated between folds. The scanner audit in 78d shows
# why this cannot provide a disjoint-chip test in cortex. Preserve it
# as a separate sensitivity, including HxD6 and HxD8.
d <- array_probes("documented")
experiment <- split_assays(assay_percentages(d),0L)
signal <- experiment$train$AK_h-experiment$train$AC_h
example <- response_fifths(signal,integer(nrow(d)),rep(TRUE,nrow(d)))
print(head(data.frame(d[example$low,c("Probe_ID","chrom","start")],training=signal[example$low])))
print(held_out_gradient(experiment$test,example) %>% filter(mark=="h") %>% select(assay,effect,lo,hi))

# 2. Match on bACE and lab H octiles, or add S and probe design.
# Here S is first cut into eight, then grouped as 3, 3 and 2 bins.
# The separate chip analysis uses true thirds. Learn these cuts
# on the entire panel before subsetting to active long genes.
for (version in versions) {
  folder <- array_path(version)
  probes <- array_probes(version)
  assays <- assay_percentages(probes)
  masks <- readRDS(file.path(folder,"region_masks.rds"))
  groups <- list(all=rep(TRUE,nrow(probes)),long_both=masks$long_both)
  samples <- assignments <- estimates <- balance <- cells <- edges <- list()
  strata <- changes <- list()
  for (fold in 0:1) {
    trial <- split_assays(assays,fold)
    train <- trial$train
    samples[[fold+1L]] <- trial$ids
    cuts <- lapply(train[baseline],probe_quantiles,groups=8L)
    for (measure in baseline) edges[[paste(fold,measure)]] <- data.frame(
                     test_fold=fold,measure,cuts[[measure]]$edges)
    h <- 8L*cuts$WT_h$code+cuts$AC_h$code
    combined <- 2L*(9L*h+3L*(cuts$WT_s$code%/%3L)+(cuts$AC_s$code%/%3L))+(probes$type=="I")
    levels <- list(none=integer(nrow(probes)),h=h,full=combined)
    signals <- training_changes(train)
    for (rule in names(levels)) strata[[paste("original",fold,rule,sep=".")]] <- levels[[rule]]
    for (score in names(signals)) changes[[paste("original",fold,score,sep=".")]] <- signals[[score]]

    # 3. Re-rank within each subset and stratum. Preserve individual
    # sample gradients, both tails' normal levels and the number
    # selected per stratum. A negative effect repeats the ordering.
    for (group in names(groups)) for (rule in names(levels)) for (score in names(signals)) {
      selected <- response_fifths(signals[[score]],levels[[rule]],groups[[group]])
      key <- paste("original",fold,score,group,rule,sep=".")
      labels <- list(test_fold=fold,train_score=score,subset=group,match=rule,n_each=length(selected$low))
      assignments[[key]] <- selected$index
      cells[[key]] <- data.frame(labels,selected$counts)
      for (direction in c("loss","gain")) {
        i <- if (direction=="loss") selected$low else selected$high
        norms <- vapply(train[baseline],function(x) mean(x[i]),0.0)
        balance[[paste(key,direction)]] <- data.frame(labels,selection=direction,
                       train_delta=mean(signals[[score]][i]),as.list(norms))
      }
      effects <- held_out_gradient(trial$test,selected)
      estimates[[key]] <- data.frame(labels,effects)
    }
  }
  table <- bind_rows(estimates)
  print(filter(table,train_score=="AK",subset=="all",match=="full",mark=="h") %>%
               select(test_fold,assay,n_each,effect,lo,hi))
  saveRDS(list(assignments=assignments,masks=strata,signals=changes),
          file.path(folder,"original_selection.rds"))
  write_precise(bind_rows(samples),file.path(folder,"original_samples.tsv"))
  write_precise(bind_rows(cells),file.path(folder,"original_strata.tsv.gz"))
  write_precise(bind_rows(edges),file.path(folder,"original_edges.tsv"))
  write_precise(bind_rows(balance),file.path(folder,"cortex_balance.tsv"))
  write_precise(select(table,test_fold,train_score,subset,match,assay,mark,method,se,df),
                    file.path(folder,"original_intervals.tsv"))
  write_precise(select(table,-se,-df,-method,-n_ctrl,-n_mut),file.path(folder,"cortex_transfer.tsv.gz"))
  cat(nrow(table),"odd/even comparisons in",folder,"\n")
}
