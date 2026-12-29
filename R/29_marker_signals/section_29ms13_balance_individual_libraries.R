# 29_marker_signals/section_29ms13_balance_individual_libraries.R
# How much K36 signal remains after balancing every measured preparation?
# Unit    one K36 split, position and set of individual raw and log count covariates
# Inputs  29ms12 named terms, 29ms10 K36 center design, 29s01–02 flank selection
# Outputs 29_marker_signals/tables/ condition_counts support, assignments, balance and weights for three marker sets
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms13_balance_individual_libraries.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/count_balance.R")
d <- marker_profiles()
sites <- side_sites()
center_k36 <- k36_panels(d,six=TRUE)
flank_k36 <- side_k36()
profiles <- readRDS(file.path(marker_root,"individual_count_terms.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
stopifnot(identical(profiles$center,d$landmark),identical(profiles$flanks,sites$landmark))

# 29ms13.1  Inspect a model balancing ten individual H3K27ac libraries ----
# Each library enters both before and after log transformation,
# in addition to the first and second moments of mask visibility.
# For a flank the two terms subtract left from right.
example <- profiles$fields$inner
print(head(example$visibility))
print(head(example$ac[,c(1L,11L)]))
print(names(count_adjustments))

# 29ms13.2  Assess every planned model and retain failed fits explicitly ----
# The archived acetylation model is the first stage. The additional
# code paths then balance H2AK119ub, the two marks jointly, and
# finally H3K27me1. Keep every term's remaining difference even
# when it was omitted from the corresponding matching model.
for (stage in names(count_stages)) {
  labels <- c("visibility",count_stages[[stage]])
  allowed <- vapply(count_adjustments,function(fields)all(fields %in% labels),TRUE)
  plans <- expand.grid(model=names(count_adjustments)[allowed],
           band=c("center",bands),stringsAsFactors=FALSE)
  fit_model <- function(i) {
    band <- plans$band[i]
    center <- band=="center"
    x <- if (center) d else sites
    k36 <- if (center) center_k36 else flank_k36
    fields <- profiles$fields[[band]][labels]
    count_study(x,k36,band,plans$model[i],fields)
  }
  fits <- parallel::mclapply(seq_len(nrow(plans)),fit_model,mc.cores=workers)
  bad <- which(!vapply(fits,is.list,TRUE))
  if (length(bad)) stop(stage," ",bad[1L]," ",fits[[bad[1L]]])
  names(fits) <- paste(plans$band,plans$model)
  support <- rbindlist(lapply(fits,"[[","support"),fill=TRUE)
  failed <- rbindlist(lapply(fits,"[[","failed"),fill=TRUE)
  if (!nrow(failed)) failed <- data.table(region=character(),adjust=character(),n_regions=integer(),
       n_features=integer(),tag=character(),split=integer(),error=character())
  weights <- rbindlist(lapply(fits,"[[","weights"))
  balance <- rbindlist(lapply(fits,"[[","checks"))
  print(support[,.(fits=.N,held_K36=mean(held),min_ess=min(minimum_ess)),by=.(region,adjust,n_features)])
  print(balance[matched==TRUE,.(max_difference=max(abs(difference))),by=term])
  prefix <- count_prefix(stage)
  write_precise(support,paste0(prefix,"support.tsv.gz"))
  write_precise(failed,paste0(prefix,"unsupported.tsv"))
  write_precise(weights,paste0(prefix,"weights.tsv.gz"))
  write_precise(balance,paste0(prefix,"balance.tsv.gz"))
  saveRDS(lapply(fits,"[[","picks"),paste0(prefix,"membership.rds"))
  cat("Saved",nrow(support),"individual fits and",nrow(failed),"unsupported cases at",prefix,"\n")
}
