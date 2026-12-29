# 62_mixture_critique/section_62w_sampling_intervals.R
# Is the M versus H contrast detectably different between disjoint draws?
# Unit    Mean slope over four adult pairs and two early selections, in points per score SD.
# Inputs  62v omission fits and their support, 62t2 uniform rescreen estimates.
# Outputs 62_mixture_critique/tables/sampling.tsv, sampling_omissions.rds and sampling_partitions.tsv.
# From research/R run   Rscript 62_mixture_critique/section_62w_sampling_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/pool_strands.R")
destination <- Sys.getenv("DNA_SAMPLING_OUTPUT",out)
fits <- readRDS(file.path(destination,"sampling_fits.rds"))
support <- read.delim(file.path(destination,"sampling_support.tsv"))
checks <- read.delim(file.path(out,"rescreen.tsv"))
tags <- with(support,paste(sample,pair,screen,sep="_"))
stopifnot(identical(names(fits),tags),!anyDuplicated(tags))

# 1. Never count the repeated early screens as new adult pairs.
# Keep the same omitted chromosome in each model before averaging.
panels <- unique(support$sample)
estimates <- list()
for (panel in panels) {
  rows <- which(support$sample==panel)
  stopifnot(length(rows)==8L,all(table(support$pair[rows])==2L))
  slopes <- lapply(fits[rows],function(f) f[,"A",])
  estimates[[panel]] <- Reduce("+",slopes)/length(slopes)
}
uniform <- estimates$uniform["full",chemical_fields]
base <- checks[checks$exclude=="none",paste0("coef_1_",chemical_fields)]
stopifnot(max(abs(uniform-as.numeric(base)))<1e-9)
print(rbind(uniform,target=estimates$target["full",chemical_fields]))

# 2. Overlapping draws can share both sites and donors. The disjoint
# comparison eliminates shared sites, retaining the paired omission.
estimates$uniform_minus_target <- estimates$uniform-estimates$target
estimates$disjoint_difference <- estimates$uniform_only-estimates$target_only
print(head(estimates$disjoint_difference))
saveRDS(estimates,file.path(destination,"sampling_omissions.rds"))

# 3. Use t with 18 df and the delete-one jackknife factor 18/19
# times the sum of squared deviations of the 19 omitted estimates.
intervals <- bind_rows(lapply(names(estimates),function(panel) {
  z <- genomic_interval(estimates[[panel]])
  data.frame(sample=panel,term=z$measure,z[c("value","lo","hi")])
}))
print(intervals %>% filter(!startsWith(sample,"partition"),term=="M_minus_H"))
write_precise(intervals,file.path(destination,"sampling.tsv"))

# 4. The partition check was prompted by the small panel's near tie.
# For two negative changes M minus H ≥ 0 means a larger fall in H.
# Count the historical signed comparison and inspect both signs too.
parts <- intervals %>% filter(startsWith(sample,"partition"),term=="M_minus_H")
component <- function(term_name) {
  z <- intervals[intervals$term==term_name,]
  z$value[match(parts$sample,z$sample)]
}
parts$M <- component("M")
parts$H <- component("H")
parts$both_fall <- parts$M<0 & parts$H<0
parts$H_decrease_at_least_M <- parts$value>=0
stopifnot(max(abs(parts$value-(parts$M-parts$H)))<1e-9)
print(summary(parts$value))
print(table(both_fall=parts$both_fall,larger_H=parts$H_decrease_at_least_M))
write_precise(parts,file.path(destination,"sampling_partitions.tsv"))
cat("Saved",nrow(intervals),"sample-term intervals in",destination,"\n")
