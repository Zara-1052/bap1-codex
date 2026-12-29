# 78_cortical_tet/section_78g_chip_split.R
# Can a Bap1-sensitive probe set predict held-out Tet1 response on separate chips?
# Unit: a held-out animal or lab pool gradient between the training fifths.
# Inputs: 78b shared probes, 78d verified split and 71d lab ordering.
# Outputs: 78_cortical_tet/{documented,historical}/array_heldout.tsv,
# chip_selection.rds, chip_samples.tsv, chip_edges.tsv, chip_strata.tsv.gz
# and chip_intervals.tsv
# Working directory: research/R
# Rscript 78_cortical_tet/section_78g_chip_split.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/response_fifths.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
versions <- c("documented","historical")
sizes <- c(AC_h=8L,AC_s=3L,WT_h=8L,WT_s=3L)

# 1. Cortex sample numbers 1–4 are held out together. In the
# other direction HxD has only two test mice, 5 and 7. Excluding
# HxD8 keeps one chip from crossing the split. HxD6 was unmatched.
# The lab comparison holds out both sexes in the same adult batch.
for (version in versions) {
  folder <- array_path(version)
  probes <- array_probes(version)
  link <- read.delim(file.path(folder,"array_correspondence.tsv"),colClasses=c(chip="character"))
  stopifnot(!length(intersect(link$chip[link$half==0],link$chip[link$half==1])),
            !any(startsWith(link$processed,"Hxd6_") | startsWith(link$processed,"Hxd8_")))
  assays <- assay_percentages(probes)
  assignments <- strata <- changes <- estimates <- cells <- samples <- edges <- list()
  for (fold in 0:1) {
    trial <- split_assays(assays,fold,link)
    samples[[fold+1L]] <- trial$ids
    print(filter(trial$ids,key %in% c("Hxd_h","AK_h")))
    train <- trial$train
    signals <- training_changes(train)
    for (score in names(signals)) changes[[paste("chip",fold,score,sep=".")]] <- signals[[score]]

    # 2. Match within design I or II and on control H and S in
    # both experiments. A sensitivity uses equally weighted means
    # across genotypes, including both Tet1 perturbations.
    controls <- train[names(sizes)]
    average <- list(AC_h=(train$AC_h+train$AK_h)/2,AC_s=(train$AC_s+train$AK_s)/2,
          WT_h=(train$WT_h+train$Hxd_h+train$KO_h)/3,WT_s=(train$WT_s+train$Hxd_s+train$KO_s)/3)
    backgrounds <- list(controls=controls,mean=average)
    levels <- list(none=integer(nrow(probes)))
    for (rule in names(backgrounds)) {
      group <- integer(nrow(probes))
      for (measure in names(sizes)) {
        cut <- probe_quantiles(backgrounds[[rule]][[measure]],sizes[measure])
        group <- unname(sizes[measure])*group+cut$code
        edges[[paste(fold,rule,measure)]] <- data.frame(test_fold=fold,match=rule,measure,cut$edges)
      }
      levels[[rule]] <- 2L*group+(probes$type=="I")
    }

    # 3. Inspect one Bap1 test. Rank on the training Bap1 change.
    # Measure HxD, KO and Bap1 in held-out material, using the same
    # selected probe IDs for each held-out experiment.
    example <- response_fifths(signals$AK,levels$controls,rep(TRUE,nrow(probes)))
    print(head(data.frame(probes[example$low,c("Probe_ID","chrom","start")],
            training_H=signals$AK[example$low],stratum=levels$controls[example$low])))
    print(held_out_gradient(trial$test,example,chip=TRUE) %>% filter(mark=="h") %>%
               select(assay,n_mut,n_ctrl,effect,lo,hi))

    # 4. The group sizes within a stratum give the number per
    # fifth. Keep a separate assignment for every training response.
    for (rule in names(levels)) {
      strata[[paste("chip",fold,rule,sep=".")]] <- levels[[rule]]
      for (score in names(signals)) {
        key <- paste("chip",fold,score,"all",rule,sep=".")
        selection <- response_fifths(signals[[score]],levels[[rule]],rep(TRUE,nrow(probes)))
        labels <- list(test_fold=fold,train_score=score,match=rule,n_each=length(selection$low))
        assignments[[key]] <- selection$index
        cells[[key]] <- data.frame(labels,selection$counts)
        estimate <- held_out_gradient(trial$test,selection,chip=TRUE)
        estimates[[key]] <- data.frame(labels,estimate)
      }
    }
  }
  results <- bind_rows(estimates) %>% rename(lower=lo,upper=hi)
  print(filter(results,match=="controls",mark=="h") %>%
          select(test_fold,train_score,assay,n_each,effect,lower,upper))
  write_precise(bind_rows(samples),file.path(folder,"chip_samples.tsv"))
  write_precise(bind_rows(cells),file.path(folder,"chip_strata.tsv.gz"))
  write_precise(bind_rows(edges),file.path(folder,"chip_edges.tsv"))
  write_precise(select(results,test_fold,train_score,match,assay,mark,method,se,df),
                   file.path(folder,"chip_intervals.tsv"))
  write_precise(select(results,-method,-df,-se,-ctrl,-mut),file.path(folder,"array_heldout.tsv"))
  saveRDS(list(assignments=assignments,masks=strata,signals=changes),
                 file.path(folder,"chip_selection.rds"))
  cat(nrow(results),"held-out comparisons in",folder,"\n")
}
