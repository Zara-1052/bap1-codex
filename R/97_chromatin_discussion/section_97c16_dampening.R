# 97_chromatin_discussion/section_97c16_dampening.R
# Could weaker separation of normal activities account for both response patterns?
# Unit    One H3K27ac or H2AK119ub library, using fixed weights for later and earlier sites.
# Inputs  87t02 counts, 87t06 external groups and 87u02 response constraints.
# Outputs 97_chromatin_discussion/tables/dampening_* for Frank and Zhao comparisons.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c16_dampening.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

source("87_activity_history/history_groups.R")
source("87_activity_limits/curve_limits.R")
folder <- "87_activity_history/tables"
sites <- readRDS(file.path(folder,"matrix.rds"))
cohort <- read.delim(file.path(folder,"libraries.tsv"))
groups <- readRDS(file.path(folder,"history_groups.rds"))
frank <- history_pair(groups,"FrankPeaks","raw")
zhao <- history_pair(groups,"Zhao")
stopifnot(nrow(frank)==nrow(sites),nrow(zhao)==nrow(sites))

# 1. Frank's two groups have reproducible H3K27ac peaks at P60 only
# or P7 only. In each library, estimate the log ratio of their mean
# center counts. If the sign in controls reverses with age, moving
# both ratios toward zero generates opposite genotype contrasts.
ac <- filter(cohort,mark=="ac")
activity <- as.matrix(sites[ac$sample])
ratio <- crossprod(frank,activity)
late_early <- log2(ratio["high",]/ratio["low",])
frank_summary <- function(value,version) {
  z <- data.frame(ac[c("age","genotype")],value) %>% group_by(age) %>%
    summarise(ctrl=mean(value[genotype=="ctrl"]),mut=mean(value[genotype=="mut"]),
       effect=mut-ctrl,kappa=-effect/ctrl,.groups="drop")
  z %>% mutate(version=version,common_kappa=mean(kappa),
      predicted=-common_kappa*ctrl,observed_reversal=prod(sign(effect))<0,
      predicted_reversal=prod(sign(predicted))<0)
}
# The first calculation used the ratios printed to six significant
# digits. Keep the full values alongside that version.
history <- bind_rows(frank_summary(as.numeric(sprintf("%.6g",late_early)),"reported"),
                     frank_summary(late_early,"full_precision"))
print(as.data.frame(history))
write_precise(history,file.path(out,"dampening_frank.tsv"))

# 2. In the independent Zhao ranking the two tails are balanced for
# P14 activity and the normal Frank trajectory. Follow one adult
# H3K27ac control through the normalized counts and fixed weights.
adult <- filter(cohort,age=="adult")
print(colSums(zhao>0))
print(1/colSums(zhao^2))
counts <- as.matrix(sites[adult$sample])
cpm <- sweep(counts*1e6,2,adult$total,"/")
first <- which(adult$mark=="ac" & adult$genotype=="ctrl")[1]
trace <- data.frame(sites[c("panel","source_index","chrom","center")],zhao,
                    count=counts[,first],cpm=cpm[,first])
print(head(filter(trace,high>0)))
print(sum(trace$cpm*trace$high))
signal <- crossprod(zhao,cpm)
stopifnot(all(signal>0),all(abs(colSums(zhao)-1)<1e-11))
observations <- adult %>% select(mark,sample,date,genotype) %>%
    mutate(later=log2(signal["high",]),earlier=log2(signal["low",]),observed=later-earlier)
write_precise(observations,file.path(out,"dampening_libraries.tsv"))

# Estimate mutant minus control on log2 CPM, allowing each date
# a different intercept. Keep both mark effects separate.
compare_age_groups <- function(d,which_group) {
  d$signal <- d[[which_group]]
  d$mutant <- as.integer(d$genotype=="mut")
  fit <- lm(signal~mutant+factor(date),data=d)
  limits <- confint(fit,"mutant",level=.95)
  data.frame(group=which_group,n=nrow(d),delta=unname(coef(fit)["mutant"]),
      lo=limits[1],hi=limits[2])
}
by_mark <- function(id) {
  d <- filter(observations,mark==id)
  bind_rows(lapply(c("later","earlier","observed"),function(group) compare_age_groups(d,group))) %>%
    mutate(mark=id)
}
effects <- bind_rows(by_mark("ac"),by_mark("ub"))
print(effects)
write_precise(effects,file.path(out,"dampening_changes.tsv"))

# 3. Even allowing a different response curve for each measured
# control, can any reach the lowest mutant ratio? Equal counts must
# map to equal outputs. Adjacent positive counts x1 < x2 allow
# 1 <= y2/y1 <= x2/x1. At zero the output may range up to the
# first positive output. Inspect the maximizing curve for one mouse.
ctrl <- which(adult$mark=="ac" & adult$genotype=="ctrl")
mut <- which(adult$mark=="ac" & adult$genotype=="mut")
example <- extremes(support(counts[,first],zhao),show_curve=TRUE)
print(head(example$curve))
print(example$bounds)
bounds <- t(vapply(ctrl,function(i) limits(counts[,i],zhao),c(lower=0,upper=0)))
controls <- data.frame(sample=adult$sample[ctrl],bounds)
minimum_mut <- min(observations$observed[mut])
controls$shortfall <- minimum_mut-controls$upper
print(controls)
write_precise(controls,file.path(out,"dampening_bounds.tsv"))
cat("Smallest adult mutant",minimum_mut,"largest control limit",max(controls$upper),"\n")
cat("Saved activity contrasts and control bounds in",out,"\n")

