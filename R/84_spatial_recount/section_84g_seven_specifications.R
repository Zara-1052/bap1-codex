# 84_spatial_recount/section_84g_seven_specifications.R
# Do control overlap, crowded neighborhoods or track scaling explain the profile?
# Unit: one fitted group in a rotation, DNA fold and specification.
# Inputs: 81d DNA, 82a dates, 82d primary weights and 84d–e support and signals.
# Outputs: 84_spatial_recount/fits/{four_weights.rds,four_inputs.tsv}
#          and tables/{refits.tsv.gz,models.tsv}
# Working directory: research/R
# Rscript 84_spatial_recount/section_84g_seven_specifications.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/refitted_effects.R")
dir.create(fit_directory,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
peaks <- read_support()
dna <- element_dna(peaks)
signal <- readRDS(file.path(audit_tables,"signal.rds"))
groups <- nomination_frames()
rotations <- read_rotations()
primary <- four_groups()
arms <- c("neither","U","A","both")

# 1. Refit on disjoint centers before considering mark responses.
# Alternatively remove all six control measurements that could share
# dates or donors with an outcome. The remaining variants change which
# peaks are selected by scale or rank while keeping the control design.
models <- data.frame(
   variant=c("original","shared_controls_removed","spatially_disjoint",
             "plot_multipliers","rank","rank_plot_multipliers","rank_per_library"),
   selection=c("depth","depth","depth","plot","depth","plot","geo"),
   rule=c("group","group","group","group","rank","rank","rank"))
omit <- c("k4_core","k4_outer","k36me2_core","k36me2_outer","k27_core","k27_outer")
fixed <- lapply(0:1,function(fold) baseline_features(peaks,dna,signal,fold))
print(models)
write_precise(models,file.path(audit_tables,"models.tsv"))

# 2. Follow one retained U element. At fold 0, T9 and T11 are
# control outcomes. T8 and T10 were used for matching.
r <- rotations[1, ]
y <- evaluation_fields(dna,signal,r,0L)
sample_u <- filter(groups[[paste(r$split,"depth","group")]],group=="U")$row[1]
print(dna$core[sample_u+1L,c("row","T8","T9","T10","T11","T13","T15")])
print(y[sample_u+1L,c("core_adult","core_adult_base","mid_adult","mid_ub","mid_ac")])

# 3. Solve for four groups and check every site against the first
# implementation in chapter 82 when selection is identical. For the
# sensitivity fits, measure the same outcomes on the new population.
match_groups <- function(i,fold,variant_id,x,y) {
  r <- rotations[i, ]
  m <- models[variant_id, ]
  frame <- groups[[paste(r$split,m$selection,m$rule)]]
  if (m$variant=="spatially_disjoint") frame <- frame[peaks$no_overlap[frame$row+1L], ]
  u <- x[frame$row+1L, ]
  if (m$variant=="shared_controls_removed") u <- u[setdiff(names(u),omit)]
  id <- (2L*(i-1L)+fold)*nrow(models)+variant_id-1L
  fit <- fit_record(u,frame,arms,id)
  fit$inputs <- data.frame(fit$inputs,variant=m$variant,rot=i-1L,split=r$split,fold)
  earlier <- primary[primary$rot==i-1L & primary$fold==fold, ]
  report <- lapply(arms,function(group) {
    w <- fit$weights[fit$weights$group==group, ]
    max_weight_error <- weight_l1 <- NA_real_
    if (m$variant=="original") {
      other <- earlier[earlier$group==group, ]
      j <- match(w$row,other$row)
      stopifnot(!anyNA(j),length(j)==nrow(other),!anyDuplicated(j))
      gap <- abs(w$w-other$w[j])
      max_weight_error <- max(gap)
      weight_l1 <- sum(gap)
    }
    estimate <- arm_outcome(w$row,w$w,y)
    data.frame(variant=m$variant,rot=i-1L,split=r$split,fold,group,
               max_weight_error,weight_l1,as.list(estimate))
  })
  fit$effects <- bind_rows(report)
  fit
}

# 4. Give the two calibration folds equal weight within each rotation.
# Save the individual fits to check how much any one date matters.
rotate <- function(i) {
  parts <- list()
  for (fold in 0:1) {
    x <- add_calibration(fixed[[1L+fold]],signal,rotations[i, ])
    y <- evaluation_fields(dna,signal,rotations[i, ],fold)
    for (k in seq_len(nrow(models))) {
      parts[[length(parts)+1L]] <- match_groups(i,fold,k,x,y)
    }
  }
  cat("Completed rotation",i-1L,"split",rotations$split[i],"\n")
  parts
}
parts <- parallel::mclapply(seq_len(nrow(rotations)),rotate,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop("Rotation ",bad[1]-1L," ",parts[[bad[1]]])
fits <- do.call(c,parts)
weights <- bind_rows(lapply(fits,"[[","weights"))
inputs <- bind_rows(lapply(fits,"[[","inputs"))
results <- bind_rows(lapply(fits,"[[","effects"))
stopifnot(all(inputs$fit==seq_len(nrow(inputs))-1L),max(results$max_weight_error,na.rm=TRUE)<1e-4)
print(results %>% group_by(variant) %>% summarise(smallest=min(ess),largest=max(largest),.groups="drop"))
cat("Largest individual weight change from 82d",max(results$max_weight_error,na.rm=TRUE),"\n")
saveRDS(weights,file.path(fit_directory,"four_weights.rds"))
write_precise(inputs,file.path(fit_directory,"four_inputs.tsv"))
write_precise(results,file.path(audit_tables,"refits.tsv.gz"))
cat(nrow(weights),"individual weights and",nrow(results),"arm estimates in",audit_root,"\n")
