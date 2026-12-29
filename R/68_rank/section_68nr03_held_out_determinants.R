# 68_rank/section_68nr03_held_out_determinants.R
# Can one fixed affine response per word and strand account for the measured T gap?
# Unit: a weighted sum of four-dimensional contrasts for one mouse and one screen.
# Inputs: 68nr01 grouped chromosome totals, 53d sequence preferences.
# Outputs: tables/rank_omissions.tsv.gz, rank_rotations.tsv and rank_folds.tsv.
# Working directory: research/R
# Rscript 68_rank/section_68nr03_held_out_determinants.R

source("68_rank/affine_restriction.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
classes <- rank_classes(read_preferences())
depths <- c(5L,1L)
design <- expand.grid(sample=mouse_ids,threshold=depths,stringsAsFactors=FALSE)

# 1. A fold can supply only one reference group or the age contrast
# within each determinant. Each assignment rotates in both directions.
print(rotations)
write_precise(as.data.frame(rotations),file.path(rank_tables,"rank_rotations.tsv"))
write_precise(data.frame(chrom=autosomes,fold=fold_sets),file.path(rank_tables,"rank_folds.tsv"))
observations <- lapply(autosomes,function(chr) readRDS(rank_file(chr)))

# 2. Keep the same sample and depth rule on all axes. Delete an
# entire chromosome at once, then recheck word support for every
# reference group and recompute the four mean differences.
measure_rank <- function(i) {
  sample <- design$sample[i]
  threshold <- design$threshold[i]
  sets <- lapply(observations,function(a) a[sample,as.character(threshold),,,])
  full <- pool_folds(sets)
  estimates <- list()
  for (omit in 0:19) {
    current <- full
    if (omit>0L) {
      fold <- fold_sets[omit]
      current[[fold]] <- full[[fold]]-sets[[omit]]
      stopifnot(min(current[[fold]][,,"n"])>=0)
    }
    result <- rank_statistics(current,classes)
    estimates[[omit+1L]] <- data.frame(sample,threshold,omit,result)
  }
  cat(sample,threshold,"finished 20 assignments\n")
  dplyr::bind_rows(estimates)
}
parts <- parallel::mclapply(seq_len(nrow(design)),measure_rank,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(design$sample[bad[1]]," ",parts[[bad[1]]])
results <- dplyr::bind_rows(parts)
print(subset(results,threshold==5 & omit==0 & base=="reported" & group=="both"))
write_precise(results,file.path(rank_tables,"rank_omissions.tsv.gz"))
cat("Saved",nrow(results),"word-class results in",rank_tables,"\n")
