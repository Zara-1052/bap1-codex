# 29_residue/section_29re04_weight_the_declines.R
# When the two declines are similar, does H3K36me2 still differ in the reserved measurements?
# Unit    one higher or lower group for each of three cutoffs and 144 animal assignments
# Inputs  29re02 marker arrays, basal covariates and direct-count extension
# Outputs 29_residue/tables/ support, failed fits, split and pooled weights and group measurements by version
# From research/R in mariner_env run
# Rscript 29_residue/section_29re04_weight_the_declines.R

library(data.table)
setDTthreads(1L)
source("29_residue/balance_three_marks.R")
out <- residue_root
measured <- readRDS(file.path(out,"marker_arrays.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
methods <- c("raw","adjusted")
fields <- c("held_weighted","held_sign_weighted","use_me1","use_tri","use_k","held_me1","held_tri",
            "held_k","held_subtract_A","held_subtract_B","ac_d","ub_d","window_ctrl","initial_rna")

# 29re04.1  Inspect the first fitted nomination ----
# Match on the two changes used to define the common declines,
# separate control H3K36me2, location, activity, RNA and sequence.
# The adjustment does not condition on the H3K27me3 readout.
example <- balance_markers(1L,measured,"initial")
print(example$terms)
print(example$support[cut=="nominal",.(method,arm,n,effective,use_tri,use_me1,
      held_k,held_tri,held_me1,held_weighted,max_smd)])

# 29re04.2  Refit every split, then give each supported assignment equal mass ----
# Each threshold and matching rule needs all 144 successful fits.
# Equal arm mass holds separately in each split. The effective
# size of the pooled weight is recomputed across unique sites.
for (phase in periods) {
  prefix <- file.path(out,paste0("residue_",phase,"_"))
  fits <- parallel::mclapply(seq_along(measured$plans),balance_markers,measurements=measured,
                           phase=phase,mc.cores=workers)
  errors <- which(!vapply(fits,is.list,TRUE))
  if (length(errors)) stop("Review split ",errors[1L]," ",fits[[errors[1L]]])
  support <- rbindlist(lapply(fits,"[[","support"))
  failed <- rbindlist(lapply(fits,"[[","failed"))
  if (!ncol(failed)) failed <- data.table(cut=character(),method=character(),split=integer(),
                                        rotation=integer(),reason=character())
  stopifnot(nrow(support)+2L*nrow(failed)==2L*length(fits)*length(cuts)*length(methods))
  weights <- means <- list()
  for (cut_name in names(cuts)) for (policy in methods) {
    label <- paste(cut_name,policy,sep="_")
    assigned <- lapply(fits,function(fit)fit$weights[[label]])
    if (any(vapply(assigned,is.null,TRUE))) next
    w <- Reduce("+",assigned)/length(assigned)
    stopifnot(max(abs(colSums(w)-1))<1e-10)
    weights[[label]] <- data.table(higher=w[,1],lower=w[,2],cut=cut_name,method=policy,
         landmark=measured$sites$landmark)
    selected <- support[cut==cut_name & method==policy]
    for (j in 1:2) {
      a <- selected[arm==residue_arms[j]]
      stopifnot(nrow(a)==length(assigned))
      quality <- data.table(cut=cut_name,method=policy,arm=residue_arms[j],
          across_sites=sum(w[,j]>0),effective_total=1/sum(w[,j]^2),
          n_min=min(a$n),n_max=max(a$n),ess_min=min(a$effective),
          min_confirm=min(a$n_held),max_confirm=max(a$n_held))
      means[[length(means)+1L]] <- cbind(quality,a[,lapply(.SD,mean),.SDcols=fields])
    }
  }
  summary <- rbindlist(means)
  print(summary[cut=="nominal",.(method,arm,across_sites,effective_total,held_k,held_me1,
        held_tri,held_subtract_A,held_subtract_B)])
  write_precise(support,paste0(prefix,"support.tsv.gz"))
  write_precise(failed,paste0(prefix,"failed.tsv"))
  write_precise(summary,paste0(prefix,"groups.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  saveRDS(lapply(fits,function(x)x[c("terms","weights")]),paste0(prefix,"split_weights.rds"))
  cat(phase,nrow(failed),"unsupported fits,",length(weights),"complete schemes in",out,"\n")
}
