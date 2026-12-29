# 56_mixtures/section_56mx04_compatible_mixtures.R
# How much mature-cell DNA would have to be redistributed to explain the pilot?
# Unit: a change of mixture weights for one specified set of endpoints.
# Inputs: 56mx03 reference_sets.rds, including sensitivity without text rounding.
# Outputs: 56_mixtures/tables/mixture_{bounds,solutions,residuals}.tsv.gz,
# tables/full_precision variants and precision_effects.tsv.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx04_compatible_mixtures.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/weight_changes.R")
reference <- read_reference(mixture_folder)
alternate_folder <- file.path(mixture_folder,"full_precision")
unrounded <- read_reference(alternate_folder)
changes <- c("any","granule_loss")

# 1. Move exactly one fifth of class 1 to class 3. Reversing just
# the second target cannot be achieved by removing class 1 alone.
example <- rbind(c(5,2,0),c(99,79,49))
known <- minimum_reallocation(example,c(-1,-10),c(0,0),1)
impossible <- minimum_reallocation(example,c(-1,10),c(0,0),1)
print(known)
stopifnot(abs(known$minimum-.2)<1e-8,is.na(impossible$minimum))

# 2. For the primary strand-only question, the largest possible change
# per unit of shifted mass is the range across observed cell classes.
# This ratio is a lower bound on needed movement, not an estimated fraction.
first <- weight_design(reference,"local","paired_normal","strand")
print(first$x)
ratio <- -first$target/diff(range(first$x))
print(ratio)
solution <- solve_reference(first,"local","paired_normal","strand","any","points")
print(solution$bound)
print(filter(solution$solution,abs(net_change)>1e-10))

# 3. Ask which combinations of strand and mean targets can share
# a single change of weights. The relaxed tolerances allow variation
# in points per SD for the slope and percentage points for the means.
# A missing minimum means even the uncapped problem has no solution.
compare_mixtures <- function(inputs,folder) {
  results <- list()
  for (method in names(inputs$classes$both)) for (pilot in inputs$pilot$pilot) {
    if (pilot!="paired_normal" && !method %in% c("local","cal7")) next
    for (test in names(bound_types)) {
      fields <- bound_types[[test]]
      if (!all(fields %in% names(inputs$classes$both[[method]]))) next
      if (pilot!="paired_normal" && !"gain_A" %in% fields) next
      d <- weight_design(inputs,method,pilot,test)
      for (tolerance in names(allowance)) for (source in changes) {
        results[[length(results)+1L]] <- solve_reference(d,method,pilot,test,source,tolerance)
      }
    }
  }
  bounds <- bind_rows(lapply(results,"[[","bound"))
  solutions <- bind_rows(lapply(results,"[[","solution"))
  residuals <- bind_rows(lapply(results,"[[","fit"))
  stopifnot(!anyDuplicated(bounds[weight_key]))
  write_precise(bounds,file.path(folder,"mixture_bounds.tsv.gz"))
  write_precise(solutions,file.path(folder,"mixture_solutions.tsv.gz"))
  write_precise(residuals,file.path(folder,"mixture_residuals.tsv.gz"))
  cat(nrow(bounds),"problems,",sum(bounds$can_fit),"compatible and",sum(is.na(bounds$minimum)),
      "without any solution in",folder,"\n")
  bounds
}
primary <- compare_mixtures(reference,mixture_folder)
print(primary %>% filter(method=="local",pilot=="paired_normal",source=="any") %>%
            select(test,tolerance,minimum,can_fit))

# 4. Inspect every change after removing the ten-digit file handoff.
# Preserve missing minima and any switch of the decision at one.
sensitivity <- compare_mixtures(unrounded,alternate_folder)
comparison <- inner_join(primary,sensitivity,by=weight_key,suffix=c("_printed","_full"),
              relationship="one-to-one") %>%
  mutate(delta=minimum_full-minimum_printed,availability_change=xor(is.na(minimum_full),is.na(minimum_printed)),
         compatibility_change=can_fit_printed!=can_fit_full)
stopifnot(nrow(comparison)==nrow(primary),nrow(primary)==nrow(sensitivity))
print(comparison %>% summarise(maximum=max(abs(delta),na.rm=TRUE),
              changed=sum(compatibility_change),missing=sum(availability_change)))
write_precise(comparison,file.path(mixture_folder,"precision_effects.tsv"))
