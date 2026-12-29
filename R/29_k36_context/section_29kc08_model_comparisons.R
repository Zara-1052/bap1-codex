# 29_k36_context/section_29kc08_model_comparisons.R
# Can a ranked screen improve on the earlier 694-site rule for finding new H3K27me3 peaks?
# Unit    one model and held target, with 5,000 paired draws of whole chromosomes
# Inputs  29kc06 measurements and event definitions, 29kc07 predictions
# Outputs 29_k36_context/tables/prediction/ model quality, nested differences, errors, rates and selection masks
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc08_model_comparisons.R

library(data.table)
setDTthreads(1L)
source("29_k36_context/forecast_checks.R")
out <- forecast_root
models <- families()
changes <- extensions()
fraction <- .15
d <- readRDS(file.path(out,"propensity_normal_inputs.rds"))
chr <- match(d$chrom,autosomes)
cases <- d$new_site
earlier <- d$joint_rule
count <- as.integer(round(fraction*nrow(d)))
stopifnot(count==713L,!anyNA(chr),all(tabulate(chr,19L)>0L))

# 29kc08.1  Freeze a single set of chromosome multiplicities ----
# This analysis uses numeric chromosome order. The draw
# generator does not see the outcomes. Resample saved test
# errors and counts without re-fitting the regression.
draws <- chromosome_draws(d$chrom,920014L,5000L)
colnames(draws) <- autosomes
saveRDS(draws,file.path(out,"draws.rds"))
hash <- vapply(d$landmark,digest::digest,"",algo="sha256",serialize=FALSE)
stopifnot(!anyDuplicated(hash))
prior <- screen_rate(earlier,cases,chr,draws)
stopifnot(prior$info$high==694L,prior$info$high_count==41L)
print(prior$info)
write_precise(prior$info,file.path(out,"prior_capture.tsv"))

# 29kc08.2  Inspect the independent normal model first ----
# The new-site endpoint is binary, while the fitted response
# is measured log signal. Check the screen and rank AUC using
# exactly the same sites as for the earlier threshold.
example <- readRDS(file.path(out,"propensity_normal_prediction.rds"))
first <- example[training=="all" & target=="mutant"]
selected <- top_fraction(first$normal,cases,hash,count)
print(table(selected=selected$top,earlier,new_peak=cases))
print(peak_auc(cases,first$normal,chr,draws)$auc)
print(screen_rate(selected$top,cases,chr,draws)$info)

# 29kc08.3  Score held predictions and retain every decision ----
# Q2 is one minus the ratio of the model sum of squared
# errors to the corresponding training-mean sum of squares.
# An improvement can arise without finding any extra peaks.
sum_chrom <- function(x) as.numeric(rowsum(x,chr))
for (stage in stages) {
  prefix <- file.path(out,paste0("propensity_",stage,"_"))
  observations <- readRDS(paste0(prefix,"inputs.rds"))
  predictions <- readRDS(paste0(prefix,"prediction.rds"))
  stopifnot(identical(observations$landmark,d$landmark),identical(observations$new_site,cases))
  quality <- rates <- performance <- errors <- decisions <- list()
  sets <- split(predictions,by=c("training","testing","target"))
  for (panel in sets) {
    label <- panel[1L,.(training,testing,target)]
    stopifnot(identical(panel$landmark,d$landmark))
    truth <- panel$observed
    benchmark <- sum_chrom((panel$baseline-truth)^2)
    null <- as.vector(draws%*%benchmark)
    comparisons <- list()
    for (model in names(models)) {
      key <- cbind(label,model=model)
      score <- panel[[model]]
      squared <- sum_chrom((score-truth)^2)
      q <- 1-sum(squared)/sum(benchmark)
      b <- 1-as.vector(draws%*%squared)/null
      interval <- limits(b)
      errors[[length(errors)+1L]] <- cbind(key,chrom=autosomes,n=tabulate(chr,19L),sse=squared,null=benchmark)
      auc <- peak_auc(cases,score,chr,draws)
      auc_range <- limits(auc$boot)
      tail <- top_fraction(score,cases,hash,count)
      top <- tail$top
      capture <- screen_rate(top,cases,chr,draws)
      difference <- limits(capture$share-prior$share)
      change <- capture$info$captured-prior$info$captured
      quality[[length(quality)+1L]] <- cbind(key,n=nrow(panel),Q2=q,low=interval[1L],high=interval[2L],
             mae=mean(abs(score-truth)),spearman=cor(score,truth,method="spearman"),peak_auc=auc$auc,
             auc_low=auc_range[1L],auc_high=auc_range[2L],top15=capture$info$high_count,
             at_cutoff=sum(tail$tied),accepted_ties=tail$accepted,min_top15=tail$lower,max_top15=tail$upper,
             also_old=sum(top & earlier & cases),previous_only=sum(!top & earlier & cases),
             new_only=sum(top & !earlier & cases),shared_top=sum(top & earlier),
             share_change=change,change_low=difference[1L],change_high=difference[2L])
      decisions[[length(decisions)+1L]] <- cbind(key,position=seq_len(nrow(panel)),selected=top,tied=tail$tied)
      rates[[length(rates)+1L]] <- cbind(key,event="new_site",capture$info)
      if (label$training=="all") for (event in event_names[-1L]) {
        counts <- screen_rate(top,observations[[event]],chr,draws)
        rates[[length(rates)+1L]] <- cbind(key,event=event,counts$info)
      }
      comparisons[[model]] <- list(q=q,q_draw=b,auc=auc$auc,auc_draw=auc$boot,
                                   captured_draw=capture$share,selected=top,error=squared)
    }

    # 29kc08.4  Pair the differences before taking limits ----
    for (j in seq_len(nrow(changes))) {
      from <- changes$base[j]
      to <- changes$extended[j]
      stopifnot(all(models[[from]] %in% models[[to]]),length(models[[to]])>length(models[[from]]))
      fit <- extension_gain(comparisons[[from]],comparisons[[to]],cases)
      performance[[length(performance)+1L]] <- cbind(label,changes[j],fit)
    }
  }
  result <- rbindlist(quality)
  print(result[training=="all" & target=="difference",.(model,Q2,low,high,peak_auc,top15,also_old)])
  write_precise(result,paste0(prefix,"quality.tsv"))
  write_precise(rbindlist(rates),paste0(prefix,"events.tsv"))
  write_precise(rbindlist(errors),paste0(prefix,"errors.tsv.gz"))
  write_precise(rbindlist(performance),paste0(prefix,"contrasts.tsv"))
  saveRDS(rbindlist(decisions),paste0(prefix,"decisions.rds"))
}
cat("Saved model comparisons in",out,"\n")
