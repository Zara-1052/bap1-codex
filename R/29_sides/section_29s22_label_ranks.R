# 29_sides/section_29s22_label_ranks.R
# How extreme is the observed H3K27me3 response among allowable genotype rearrangements?
# Unit    one H3K36me2 or H3K27me3 assignment at a center or distance band on each measurement scale
# Inputs  29s20 label vectors, 29s21 orientation fits, 29s05, 29h03 and 29c11 H3K27me3 signal
# Outputs 29_sides/tables/ label_plot and label_map30 sample responses, ranks and observed intervals
# From research/R in mariner_env run
# Rscript 29_sides/section_29s22_label_ranks.R

library(data.table)
setDTthreads(1L)
source("29_sides/label_responses.R")
out <- side_root
labels <- readRDS(file.path(out,"allowed_labels.rds"))
selections <- readRDS(file.path(out,"label_assignments.rds"))
centers <- timing_cohort()
d <- side_key()
stopifnot(identical(centers$landmark,selections$center),identical(d$landmark,selections$paired))
original <- which(labels$K36$labels$original)

# 29s22.1  Re-estimate H3K27me3 using each newly selected population ----
# For a fixed assignment, compare the two arms inside each library.
# Subtract controls from mutants at each age, then P12 from adult.
# Reversing K36 labels should reverse the H3K27me3 difference.
for (scale in c("plot","map30")) {
  local <- center_outcomes(scale,centers)
  sides <- me3_panel(scale,d)
  reassigned <- readouts <- actual <- masses <- summaries <- signals <- list()
  for (band in names(selections$fits)) {
    center <- band=="center"
    cohort <- if (center) centers else d
    panel <- if (center) local else sides$values[[band]]
    key <- data.table(region=band,scale=scale,scope=if (center) "center" else "paired_sides")
    fits <- selections$fits[[band]]
    vectors <- t(vapply(fits,response_vector,numeric(16L),center=center,panel=panel))
    colnames(vectors) <- colnames(local)
    rownames(vectors) <- labels$K36$labels$code
    signals[[band]] <- vectors
    early <- group_change(vectors[,1:8])
    late <- group_change(vectors[,9:16])
    result <- cbind(key,labels$K36$labels,n_sites=nrow(cohort),
             rbindlist(lapply(fits,"[[","check")),P12=early,adult=late,interaction=late-early)
    for (field in c("P12","adult","interaction")) {
      stopifnot(all(abs(result[[field]]+rev(result[[field]]))<=1e-6))
      summaries[[length(summaries)+1L]] <- cbind(key,rank_changes(result,"K36",field))
    }
    reassigned[[band]] <- result

    # 29s22.2  Hold actual K36 nominations fixed and vary the outcome labels ----
    # The observed effect uses four measured pairs per age. Alternative
    # H3K27me3 labelings preserve sex and collection date at that age.
    v <- vectors[original,]
    actual[[band]] <- cbind(key,age_effect(v[1:8],v[9:16]))
    fit <- fits[[original]]
    w <- data.table(first=numeric(nrow(cohort)),second=numeric(nrow(cohort)))
    w[fit$selected,c("first","second"):=list(fit$first,fit$second)]
    masses[[band]] <- cbind(w,key,landmark=cohort$landmark)
    for (age in age_labels) {
      use <- if (age=="P12") 1:8 else 9:16
      options <- labels[[age]]
      delta <- as.vector(options$coefficients%*%v[use])
      observed <- delta[options$labels$original]
      stopifnot(abs(observed-result[[age]][original])<1e-10)
      x <- cbind(options$labels,key,stage=age,estimate=delta)
      readouts[[length(readouts)+1L]] <- x
      summaries[[length(summaries)+1L]] <- cbind(key,stage=age,rank_changes(x,"K27","estimate"))
    }
  }

  # 29s22.3  Retain inclusive ranks as descriptive checks ----
  # These assignments are conditional on the chosen windows and
  # covariates. Exchangeability of every labeling was not established.
  prefix <- file.path(out,paste0("label_",scale))
  summary <- rbindlist(summaries,fill=TRUE)
  print(summary[,.(region,reassigned,quantity,stage,observed,n,le,ge,n_balanced)])
  write_precise(rbindlist(reassigned),paste0(prefix,"_K36.tsv"))
  write_precise(rbindlist(readouts),paste0(prefix,"_K27.tsv"))
  write_precise(rbindlist(actual),paste0(prefix,"_observed.tsv"))
  write_precise(rbindlist(masses),paste0(prefix,"_weights.tsv.gz"))
  write_precise(summary,paste0(prefix,"_summary.tsv"))
  saveRDS(signals,paste0(prefix,"_signals.rds"))
  cat("Saved all reassigned contrasts in",prefix,"\n")
}
