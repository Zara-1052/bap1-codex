# 62_mixture_critique/section_62t4_count_decisions.R
# How much do exact control cutoffs move the pool and strand comparisons?
# Unit    A window or CpG in one of 40 assignments, retaining every outcome measurement.
# Inputs  62t through 62t3, 45a tiles, 55f marker calls and the paired 57 and 58 assays.
# Outputs 62_mixture_critique/tables/rescreen_count*.tsv and rescreen_boundary_impact.tsv.
# From research/R run   Rscript 62_mixture_critique/section_62t4_count_decisions.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/pool_rescreen.R")
source("62_mixture_critique/pool_strands.R")
collections <- "55_regulatory/collections"
grid <- readRDS(file.path(out,"rescreen_grid.rds"))
plan <- read.delim(file.path(out,"rescreen_pools.tsv"))
old <- readRDS(file.path(out,"rescreen_matches.rds"))
boundary <- read.delim(file.path(out,"rescreen_boundary.tsv"))
old_results <- read.delim(file.path(out,"rescreen_assignments.tsv"))
x <- pool_windows(collections)
x$KR <- grid$KR
x$Ac <- grid$Ac
data <- paired_strands()
panel <- window_membership(data$panel,grid)
uniform <- panel %>% filter(background,!is.na(window))
depths <- setNames(lapply(pair_keys,function(pair) pair_depth(data,pair)),pair_keys)
stopifnot(identical(grid$chrom,x$chrom),all(grid$start==x$start))

# 1. Change only crossing decisions at the control cutoffs. Compact
# measurements of the held-out outcomes remain fixed. The old grid
# includes every opportunity, even a gain missed by every old screen.
changed <- boundary %>% filter(gain_changed | bin_changed) %>%
  mutate(covered=as.integer(table(factor(panel$window,levels=unique(index)))[as.character(index)]))
print(changed %>% select(screen,chrom,start,KR,Ac,fraction,gain_changed,bin_changed,covered))
write_precise(changed,file.path(out,"rescreen_count_decisions.tsv"))

# 2. The exact comparison may add a candidate, remove it, or move it
# between bins. Redo the minimum mass separately for every stratum.
renew <- function(name) {
  d <- old[[name]]
  updates <- boundary[boundary$screen==name,]
  gain <- setdiff(d$gain,updates$index[!updates$count_gain])
  gain <- sort(union(gain,updates$index[updates$count_gain]))
  ids <- gain[grid$KR[gain] | grid$Ac[gain]]
  bins <- d$bins[match(ids,d$index),,drop=FALSE]
  selected <- match(updates$index,ids)
  take <- which(!is.na(selected))
  bins[selected[take],] <- as.matrix(updates[take,colnames(bins)])
  stopifnot(!anyNA(bins))
  # Only exact bins, gain IDs and labels determine the new weights.
  screen <- list(index=ids,gain=gain)
  balance_pools(screen,grid$KR,fixed_bins=bins)
}
revised <- setNames(lapply(names(old),renew),names(old))
support <- bind_rows(lapply(names(old),function(name) {
  prior <- old[[name]]
  current <- revised[[name]]
  common <- intersect(prior$index,current$index)
  old_w <- prior$weight[match(common,prior$index)]
  new_w <- current$weight[match(common,current$index)]
  data.frame(screen=name,original=length(prior$gain),exact=length(current$gain),
             newly_eligible=length(setdiff(current$index,prior$index)),
             newly_excluded=length(setdiff(prior$index,current$index)),
             new_positive=sum(current$weight>0),old_positive=sum(prior$weight>0),
             changed_weights=sum(old_w!=new_w),changed_support=sum((old_w>0)!=(new_w>0)))
}))
print(support)
write_precise(support,file.path(out,"rescreen_count_support.tsv"))

# 3. Refit every strand slope on the same observed 0.5% panel. A
# prospective resample cannot supply a previously unobserved position.
results <- lapply(seq_len(nrow(plan)),function(i) {
  job <- plan[i,]
  balance <- revised[[job$screen]]
  change <- response_difference(x,balance,job$test_control)
  gain <- uniform$window %in% balance$gain
  values <- numeric()
  for (depth in c(1L,3L)) {
    chosen <- gain & depths[[job$source]]$both[uniform$site]>=depth
    fit <- rescreen_fit(data,job$source,uniform$site[chosen])
    values[paste0("n",depth)] <- sum(chosen)
    values[paste0("coef_",depth,"_",chemical_fields)] <- fit$coefficients["A",]
  }
  cbind(change,as.data.frame(t(values)))
})
corrected <- bind_cols(plan[1:4],bind_rows(results))
stopifnot(identical(names(corrected),names(old_results)),identical(corrected[1:4],old_results[1:4]))
summary <- corrected %>% select(-source,-discovery,-P12) %>% group_by(exclude) %>%
  summarise(across(everything(),mean),.groups="drop")
impact <- bind_rows(lapply(names(corrected)[-(1:4)],function(field) {
  before <- old_results[[field]]
  after <- corrected[[field]]
  data.frame(plan[1:4],field,before,after,delta=after-before,sign_changed=sign(before)!=sign(after))
}))
print(impact %>% group_by(field) %>%
  summarise(largest=max(abs(delta)),direction=sum(sign_changed)) %>% filter(largest>0))
write_precise(corrected,file.path(out,"rescreen_count_assignments.tsv"))
write_precise(summary,file.path(out,"rescreen_count_means.tsv"))
write_precise(impact,file.path(out,"rescreen_boundary_impact.tsv"))
cat("Saved the count-based cutoff comparison for",nrow(corrected),"assignments in",out,"\n")
