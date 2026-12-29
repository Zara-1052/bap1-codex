# 85_region_review/section_85r10_chromosome_refits.R
# Which measurements improve prediction beyond the other regional variables?
# Unit: the held prediction error on a 25 kb bin and its parent chromosome.
# Inputs: 85r01 samples, 85r07 proven zero ties, 85r09 nested comparisons.
# Outputs: 85_region_review/fits/ridge_*.rds and tables/{model_gains,refit_chrom,
#          corrected_model_gains,corrected_refit_chrom,ridge_zero_changes}.tsv
# Working directory: research/R
# Rscript 85_region_review/section_85r10_chromosome_refits.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/standardized_ridge.R")
data.table::setDTthreads(1L)
dir.create(review_fits,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
penalty <- .02
definitions <- read_review("refit_sets")
all_bins <- review_design()
pilots <- review_design(TRUE)
order_chr <- sort(autosomes,method="radix")

# 1. Train the PC1 comparison in the full cohort. All predictor means
# and standard deviations use training rows only. Each target gets
# the same penalty of 0.02 times the number of training observations.
spec <- definitions$full
pair <- filter(spec$pairs,comparison=="added_architecture")
held <- all_bins$chrom=="chr1"
x <- as.matrix(all_bins[spec$fields])
y <- as.matrix(all_bins[spec$targets])
first <- regional_loss(x,y,held,spec$models,penalty)
p <- predict_standardized(x[held, ],first$fit)
print(head(data.frame(all_bins[held,regional_keys],actual=y[held,"adult_share"],
     no_PC=p[[pair$small_id]][,"adult_share"],with_PC=p[[pair$large_id]][,"adult_share"])))
print(first$loss[,c(pair$small_id,pair$large_id)])

# 2. For each predictor set store the training moments and model
# coefficients, sufficient to reconstruct every held prediction.
evaluate <- function(name,corrected) {
  plan <- definitions[[name]]
  data <- if (startsWith(plan$panel,"pilot")) pilots else all_bins
  if (corrected) data <- remove_artificial_signs(data)
  x <- as.matrix(data[plan$fields])
  y <- as.matrix(data[plan$targets])
  stopifnot(!any(plan$targets %in% plan$fields),all(is.finite(x)),all(is.finite(y)))
  folds <- setNames(lapply(order_chr,function(chr)
       regional_loss(x,y,data$chrom==chr,plan$models,penalty)),order_chr)
  file <- paste0("ridge_",if (corrected) "ties_" else "",name,".rds")
  saveRDS(lapply(folds,"[[","fit"),file.path(review_fits,file))
  before <- after <- list()
  for (k in seq_len(nrow(plan$pairs))) {
    pair <- plan$pairs[k, ]
    for (j in seq_along(plan$targets)) {
      # Reuse the same chromosome loss in every relevant comparison.
      a <- vapply(folds,function(result) result$loss[j,pair$small_id],0)
      b <- vapply(folds,function(result) result$loss[j,pair$large_id],0)
      variance <- vapply(folds,function(result) result$variance[j],0)
      key <- data.frame(panel=plan$panel,comparison=pair$comparison,outcome=plan$targets[j])
      result <- score_change(a,b,variance)
      before[[length(before)+1L]] <- data.frame(key,chrom=order_chr,smaller_sse=a,larger_sse=b,sst=variance,row.names=NULL)
      after[[length(after)+1L]] <- data.frame(key,n=nrow(y),result)
    }
  }
  cat(name,if (corrected) "exact ties" else "historical",nrow(y),"bins and",length(plan$models),"fits per fold\n")
  list(chromosomes=bind_rows(before),summary=bind_rows(after))
}

# 3. Preserve the actual historical measurement route. Repeat after
# replacing exact ties to quantify changes in scores, intervals and wins.
jobs <- expand.grid(label=names(definitions),corrected=c(FALSE,TRUE),stringsAsFactors=FALSE)
fits <- parallel::mclapply(seq_len(nrow(jobs)),function(i) evaluate(jobs$label[i],jobs$corrected[i]),
                          mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) { print(jobs[bad[1], ]); stop(fits[[bad[1]]]) }
collect <- function(corrected) {
  results <- fits[jobs$corrected==corrected]
  scores <- bind_rows(lapply(results,"[[","summary"))
  blocks <- bind_rows(lapply(results,"[[","chromosomes"))
  keys <- c("panel","comparison","outcome")
  stopifnot(!anyDuplicated(scores[keys]),nrow(blocks)==19*nrow(scores))
  prefix <- if (corrected) "corrected_" else ""
  write_precise(scores,file.path(region_tables,paste0(prefix,"model_gains.tsv")))
  write_precise(blocks,file.path(region_tables,paste0(prefix,"refit_chrom.tsv")))
  scores
}
initial <- collect(FALSE)
corrected <- collect(TRUE)
comparison <- c("panel","comparison","outcome")
stopifnot(identical(initial[comparison],corrected[comparison]))
effects <- data.frame(initial[comparison],gain=initial$delta,new_gain=corrected$delta,
  shift=corrected$delta-initial$delta,lo_shift=corrected$genome_lo-initial$genome_lo,
  hi_shift=corrected$genome_hi-initial$genome_hi,wins_changed=initial$better!=corrected$better,
  sign_changed=sign(initial$delta)!=sign(corrected$delta),
  decision_changed=(initial$genome_lo>0)!=(corrected$genome_lo>0) |
                   (initial$genome_hi<0)!=(corrected$genome_hi<0))
print(effects[which.max(abs(effects$shift)), ])
print(colSums(effects[c("wins_changed","sign_changed","decision_changed")]))
write_precise(effects,file.path(region_tables,"ridge_zero_changes.tsv"))
print(filter(initial,panel=="full",outcome=="adult_share",grepl("RNA|PC|architecture",comparison)))
cat(nrow(initial),"model contrasts per version in",region_tables,"\n")
