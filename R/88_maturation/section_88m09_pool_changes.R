# 88_maturation/section_88m09_pool_changes.R
# How much larger is the spatial difference in adults than at P12?
# Unit: an assignment, a sex-by-pool contrast or an age interaction in percentage points.
# Inputs: 88m05 chromosome totals, 88m06 shared draws and 88m01 screen assignments.
# Outputs: tables/age_assignments.tsv, age_pools.tsv and interaction.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m09_pool_changes.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/draw_profiles.R")
origin <- read_sums("cg") %>% filter(panel=="raw_U")
assignment <- read_mature("assignments")
draws <- load_mature("chromosome_draws")
cases <- c("lab","c1_depth5","c7_depth5")

# 1. Evaluate both ages under the same spatial weights. The paired
# differences are within-age comparisons. The interaction is between
# cohorts rather than a longitudinal observation in the same animals.
pools <- results <- list()
for (support in cases) {
  x <- origin[origin$support==support,]
  profiles <- profile_draws(x,panels$raw_U,lab_names,draws)
  for (arm in names(profiles)) for (band in tests) {
    y <- profiles[[arm]][[band]]
    early <- y[,,"P12_M"]-y[,,"P12_C"]
    adult <- y[,,"adult_M"]-y[,,"adult_C"]
    levels <- list(P12=early,adult=adult,interaction=adult-early)
    for (metric in names(levels)) {
      values <- levels[[metric]]
      estimates <- rowMeans(values)
      results[[length(results)+1L]] <- data.frame(support,arm,band,metric,bootstrap_summary(estimates))
      if (metric=="interaction") next
      a <- assignment[match(colnames(values),assignment$column),]
      held <- 3L-if (metric=="P12") a$early_screen else a$adult_screen
      pools[[length(pools)+1L]] <- data.frame(support,arm,band,assignment=a$column,
           age=metric,pool=paste0(a$sex,held),estimate=values[1,],row.names=NULL)
    }
  }
}
# 2. Each pair enters twice with the other age's changed screen.
# Average those two contributions before describing pool dispersion.
estimated <- bind_rows(pools)
individual <- estimated %>% group_by(support,arm,band,age,pool) %>%
    summarize(mean=mean(estimate),size=n(),.groups="drop")
stopifnot(all(individual$size==2L))
print(filter(individual,support=="c1_depth5",arm=="difference",band=="core_outer"))
interaction <- bind_rows(results)
print(filter(interaction,support=="c1_depth5",metric=="interaction"))
write_precise(estimated,file.path(mature_tables,"age_assignments.tsv"))
write_precise(individual,file.path(mature_tables,"age_pools.tsv"))
write_precise(interaction,file.path(mature_tables,"interaction.tsv"))
cat(nrow(individual),"pool means and",nrow(interaction),"changes in",mature_tables,"\n")
