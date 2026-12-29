# 29_takei/section_29t16_image_prediction.R
# Does normal spatial information improve prediction of a Bap1 response?
# Unit    An omitted chromosome of regions, all enrolled summits or single representatives.
# Inputs  29t11 regional profiles and 29t14a summit cohorts for each image mode.
# Outputs 29_takei/tables/transfer/ takei_{median,fraction} models, errors,
#         fitted examples, feature definitions and chromosome multiplicities.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t16_image_prediction.R

library(data.table)
setDTthreads(1L)
source("29_takei/image_prediction.R")
out <- transfer
modes <- strsplit(Sys.getenv("BAP1_TAKEI_PROFILES","median,fraction"),",",fixed=TRUE)[[1L]]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
penalty <- .03
trace_models <- c("baseline","Granule_all","Bergmann_all","Purkinje_all","without_H3K27me2")
draws <- prediction_draws(51247L)
comparisons <- image_comparisons()
stopifnot(all(modes %in% c("median","fraction")),nrow(comparisons)==71L)

# 29t16.1  Predict the adult H3K27me3 response on one withheld chromosome ----
# Estimate the regression slopes after training-only centering and
# scaling. For each model, alpha is 0.03 times its training row count.
# A smaller test sum of squares favors the added spatial information.
example <- supported_regions(modes[1L])
test <- example$chrom=="chr1"
response <- as.matrix(example[,..common_targets])
first <- image_models(region_fields$minimal)
control <- ridge_prediction(as.matrix(example[,first$baseline,with=FALSE]),response,!test,test,penalty)
spatial <- ridge_prediction(as.matrix(example[,first$Granule_all,with=FALSE]),response,!test,test,penalty)
print(head(data.table(bin_id=example$bin_id[test],observed=response[test,"me3_d"],
                      baseline=control[,"me3_d"],with_images=spatial[,"me3_d"])))
cat("Chr1 regional H3K27me3 squared error",sum((response[test,"me3_d"]-control[,"me3_d"])^2),
    "before and",sum((response[test,"me3_d"]-spatial[,"me3_d"])^2),"after adding granule channels\n")

# 29t16.2  Fit all models for one fixed baseline and cohort ----
# The five originally held chromosomes provide a separate prediction
# test. Its denominator uses their own target mean. The genome-wide
# Q² denominator uses the global mean across all 19 chromosomes.
compare_baseline <- function(d,terms,targets,stamp) {
  variants <- image_models(terms)
  y <- as.matrix(d[,targets,with=FALSE])
  chrom <- d$chrom
  held <- d$held
  variance <- target_variation(y,chrom)
  hold_variance <- colSums(sweep(y[held,,drop=FALSE],2L,colMeans(y[held,,drop=FALSE]),"-")^2)
  stopifnot(min(hold_variance)>0,min(colSums(variance))>0)
  n_per_chr <- tabulate(match(chrom,prediction_chromosomes),19L)
  results <- traces <- definitions <- list()
  for (label in names(variants)) {
    columns <- variants[[label]]
    x <- as.matrix(d[,columns,with=FALSE])
    assessment <- predict_chromosomes(x,y,chrom,trace=TRUE,penalty=penalty)
    reserved <- ridge_prediction(x,y,!held,held,penalty)
    results[[label]] <- list(error=assessment$loss,held=colSums((y[held,,drop=FALSE]-reserved)^2))
    definitions[[label]] <- cbind(stamp,model=label,features=paste(columns,collapse="|"),
                       targets=paste(targets,collapse="|"))
    if (stamp$adjust %in% c("context","joint") && label %in% trace_models) {
      id <- d[,.(bin_id,chrom,held)]
      if ("landmark" %in% names(d)) id[,landmark:=d$landmark]
      frame <- cbind(id,stamp,model=label)
      for (target in targets) {
        frame[,(target):=y[,target]]
        frame[,(paste0("pred_",target)):=assessment$prediction[,target]]
      }
      traces[[label]] <- frame
    }
  }
  # A positive increment means that the first model has smaller
  # error. A single-channel omission asks what the other eight miss.
  effect <- errors <- list()
  for (j in seq_len(nrow(comparisons))) {
    pair <- comparisons[j]
    stats <- prediction_gain(results[[pair$first]],results[[pair$second]],
                variance,draws,hold_variance,n_per_chr)
    metrics <- cbind(stamp,pair,stats$summary)
    metrics[,n:=nrow(d)]
    metrics[,n_bins:=uniqueN(d$bin_id)]
    metrics[,n_held:=sum(held)]
    effect[[j]] <- metrics
    errors[[j]] <- cbind(stamp,pair,stats$errors)
  }
  cat(stamp$profile,stamp$population,stamp$adjust,nrow(d),"rows,",length(variants),"models\n")
  list(models=rbindlist(effect),errors=rbindlist(errors),traces=rbindlist(traces),
       definitions=rbindlist(definitions))
}

# 29t16.3  Keep the observed and predicted responses for the example models ----
# At summits the focal outcome adds a sixth target. Within a
# chromosome all summits sharing an image are held out together.
for (mode in modes) {
  cohorts <- list(regional=supported_regions(mode),sites=image_sites(mode,"all"),
                  single=image_sites(mode,"single"))
  results <- list()
  for (population in names(cohorts)) {
    d <- cohorts[[population]]
    fields <- if (population=="regional") region_fields else site_fields
    targets <- if (population=="regional") common_targets else local_targets
    fits <- parallel::mclapply(names(fields),function(label) {
      stamp <- data.table(profile=mode,population=population,adjust=label)
      compare_baseline(d,fields[[label]],targets,stamp)
    },mc.cores=workers)
    bad <- which(!vapply(fits,is.list,TRUE))
    if (length(bad)) stop(mode," ",population," ",fits[[bad[1L]]])
    results <- c(results,fits)
  }
  collect <- function(which) rbindlist(lapply(results,"[[",which),fill=TRUE,use.names=TRUE)
  estimates <- collect("models")
  print(estimates[target=="me3_d" & first=="Granule_all" & second=="baseline",
            .(population,adjust,n,n_held,baseline,q2,delta,low,high,improved,held_delta)])
  prefix <- file.path(out,paste0("takei_",mode,"_"))
  write_precise(estimates,paste0(prefix,"models.tsv.gz"))
  write_precise(collect("errors"),paste0(prefix,"errors.tsv.gz"))
  write_precise(collect("traces"),paste0(prefix,"fitted.tsv.gz"))
  write_precise(collect("definitions"),paste0(prefix,"specifications.tsv"))
  write_precise(as.data.table(draws),paste0(prefix,"prediction_draws.tsv.gz"))
  cat("Saved",nrow(estimates),"Q² increments and individual chromosome errors in",out,"\n")
}
