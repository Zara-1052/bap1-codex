# 97_explanations/section_97ex06_normal_profiles.R
# Could exchanging entire normal profiles generate the observed spread?
# Unit    The Ac-minus-KR gap in a single reference or held-out DNA assignment.
# Inputs  97ex05 weighted spatial assignments and 88m14 He accessions.
# Outputs 97_explanations/tables/profile_{gaps,averages,extrema,contrast}.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex06_normal_profiles.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
levels <- read.delim(file.path(out,"spatial_assignments.tsv"))
he <- read.delim("88_maturation/tables/direct_accessions.tsv")
source_name <- c(P7="Laas",P21="Laas",Granule="Liu",setNames(rep("He",nrow(he)),he$profile))
external <- names(source_name)
lab <- c("P12_C","P12_M","adult_C","adult_M")
allowed <- c(external,"P12_C","adult_C")

# 1. Compare seven measurements from three external studies, keeping
# the He animals separate. The published graph also shows the average
# for each He age. The same fixed weights apply to every profile.
common <- levels %>% filter(population=="common",band %in% c("core","outer"))
long <- common %>% dplyr::select(assignment,arm,band,all_of(c(external,lab))) %>%
  tidyr::pivot_longer(all_of(c(external,lab)),names_to="profile",values_to="pct")
gaps <- long %>% group_by(assignment,profile) %>% summarise(
  KR=pct[arm=="KR" & band=="core"],Ac=pct[arm=="Ac" & band=="core"],
  outer_KR=pct[arm=="KR" & band=="outer"],outer_Ac=pct[arm=="Ac" & band=="outer"],
  core=Ac-KR,outer=outer_Ac-outer_KR,D=core-outer,.groups="drop") %>%
  mutate(source=ifelse(profile %in% external,source_name[profile],"lab"))
stopifnot(!anyNA(gaps),all(table(gaps$profile,gaps$assignment)==1L))
averages <- gaps %>% group_by(source,profile) %>%
  summarise(across(c(KR,Ac,core,outer,D),mean),.groups="drop")
print(averages)
outside <- filter(averages,profile %in% external)
print(outside[which.max(abs(outside$core)),])
write_precise(gaps,file.path(out,"profile_gaps.tsv"))
write_precise(averages,file.path(out,"profile_averages.tsv"))

# 2. A mixture with one set of proportions across locations cannot
# have a larger D than the largest contributing profile or a smaller
# D than the smallest. Allow even the extremes to vary by assignment.
# The two lab controls supplement the seven external possibilities.
first <- filter(gaps,assignment=="w11F",profile %in% allowed)
print(first[order(first$D),])
ranges <- gaps %>% filter(profile %in% allowed) %>% group_by(assignment) %>%
   summarise(low=profile[which.min(D)],high=profile[which.max(D)],minimum=min(D),maximum=max(D),
             allowed=maximum-minimum,.groups="drop")

# 3. The large adult mutant *level* difference differs from the
# difference of genotype effects. Subtract the regional difference in
# effects too, so that the comparison with the reference range uses D.
observed <- gaps %>% filter(source=="lab") %>% group_by(assignment) %>%
   summarise(mutant_gap=core[profile=="adult_M"],control_gap=core[profile=="adult_C"],
     center_change=mutant_gap-control_gap,
     outer_change=outer[profile=="adult_M"]-outer[profile=="adult_C"],
     observed=center_change-outer_change,
     early=D[profile=="P12_M"]-D[profile=="P12_C"],interaction=observed-early,.groups="drop")
extrema <- inner_join(ranges,observed,by="assignment",relationship="one-to-one") %>%
   mutate(excess=observed-allowed)
contrast <- extrema %>% summarise(across(c(mutant_gap,control_gap,center_change,outer_change,
       observed,early,interaction,allowed,excess),mean),
       sources=n_distinct(outside$source),profiles=nrow(outside),max_external=max(abs(outside$core)))
print(extrema)
print(as.data.frame(contrast))
write_precise(extrema,file.path(out,"profile_extrema.tsv"))
write_precise(contrast,file.path(out,"profile_contrast.tsv"))
cat("Saved the spatial contrast and restricted developmental comparison in",out,"\n")
