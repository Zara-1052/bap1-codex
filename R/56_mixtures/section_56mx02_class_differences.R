# 56_mixtures/section_56mx02_class_differences.R
# Does the average strand gap in one cell class follow the same preference as granule cells?
# Unit: one paired or class-specific measurement over four control screens.
# Inputs: 56mx01 atlas_profiles.tsv.gz, full and one-chromosome omissions.
# Outputs: 56_mixtures/tables/atlas_slopes.tsv.gz and atlas_slopes_omitted.tsv.gz.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx02_class_differences.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/class_differences.R")
profiles <- profile_table()

# 1. Compare Purkinje and granule cells where they both have covered
# strands. These are class means, with a pooled estimate for each site.
# The age contrast uses the same sites and separate external animals.
matched <- profiles %>% filter(population=="both",support=="paired",category=="Purkinje",group=="gain")
print(filter(matched,split=="11",omit==0))
first <- profile_intervals(matched)
print(filter(first$effects,measurement %in% c("Purkinje_A","Granule_A","minus_granule_A","age_change_A","delta_T")))

# 2. Take the control-mutant difference and class differences within
# the same omission before calculating chromosome intervals. n_min
# and n_max record changes across full screens, not deleted sizes.
by_class <- split(profiles,do.call(paste,profiles[profile_keys]))
estimates <- lapply(by_class,profile_intervals)
summary <- bind_rows(lapply(estimates,"[[","effects"))
omissions <- bind_rows(lapply(estimates,"[[","omissions"))
stopifnot(!anyDuplicated(summary[c(profile_keys,"measurement")]))
print(summary %>% filter(population=="both",group=="gain",support=="per_class",
          measurement==paste0(category,"_A")) %>% select(category,n_min,n_max,value,lo,hi) %>% arrange(value))
write_precise(summary,file.path(mixture_folder,"atlas_slopes.tsv.gz"))
write_precise(omissions,file.path(mixture_folder,"atlas_slopes_omitted.tsv.gz"))
cat(nrow(summary),"summaries and",nrow(omissions),"retained omission series in",mixture_folder,"\n")
