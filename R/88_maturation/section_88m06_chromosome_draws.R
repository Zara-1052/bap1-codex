# 88_maturation/section_88m06_chromosome_draws.R
# How much genomic support remains after requiring the same sites in every class?
# Unit: one 19-chromosome sample shared across all profiles, assignments and windows.
# Inputs: 88m05 CG and CAC chromosome masses, including the sparse RING1B subset.
# Outputs: tables/chromosome_draws.rds, empty_groups.tsv and omitted_bounds.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m06_chromosome_draws.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/reference_ranges.R")
seed <- 786881L
repeats <- 5000L
np <- reticulate::import("numpy",convert=FALSE)

# 1. A multinomial draw gives the multiplicity of each autosome
# after drawing 19 times with replacement. Reuse the *same* draws
# for all contrasts. Prepend the original population for the point.
rng <- np$random$default_rng(seed)
draws <- array_from_file(rng$multinomial(19L,rep(1/19,19),size=repeats))
stopifnot(all(rowSums(draws)==19L))
draws <- rbind(rep(1L,19),draws)
colnames(draws) <- mature_chrom
print(head(draws))
saveRDS(draws,file.path(mature_tables,"chromosome_draws.rds"))

# 2. With 12 required CG classes, one RING1B arm has only four
# represented chromosomes. Identify every zero denominator before
# deciding which intervals have well-defined bootstrap replicates.
empty <- diagnostic <- list()
for (code in c("cg","cac")) {
  total <- read_sums(code)
  sites <- total %>% filter(band=="core")
  mass <- sites %>% select(code,support,panel,assignment,arm,chrom,weight) %>%
      tidyr::pivot_wider(names_from=chrom,values_from=weight)
  by_group <- as.matrix(mass[as.character(1:19)])
  selected_mass <- draws%*%t(by_group)
  absent <- which(selected_mass==0,arr.ind=TRUE)
  fields <- c("code","support","panel","assignment","arm")
  if (nrow(absent)) empty[[code]] <- data.frame(mass[absent[,2],fields],draw=absent[,1]-1L)
  diagnostic[[code]] <- data.frame(mass[fields],chromosomes=rowSums(by_group>0),
                       empty=colSums(selected_mass==0),first_empty=apply(selected_mass,2,function(x)
                               if (any(x==0)) which(x==0)[1]-1L else NA_integer_))
}
losses <- bind_rows(empty)
omitted <- bind_rows(diagnostic) %>% group_by(code,support,panel) %>%
    summarize(min_chromosomes=min(chromosomes),empty_cells=sum(empty),omit=any(empty>0),.groups="drop")
print(filter(omitted,omit))
print(head(losses))
write_precise(losses,file.path(mature_tables,"empty_groups.tsv"))
write_precise(omitted,file.path(mature_tables,"omitted_bounds.tsv"))
cat("Saved",repeats,"chromosome draws in",mature_tables,"\n")
