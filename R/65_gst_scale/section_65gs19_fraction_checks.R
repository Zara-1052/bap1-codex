# 65_gst_scale/section_65gs19_fraction_checks.R
# Do peak fractions plausibly contribute to the apparent age difference?
# Unit    A library-specific proportion, compared by genotype and recorded age.
# Inputs  65gs13 q30 fractions and 65gc02 age-call labels.
# Outputs 65_gst_scale/tables/ age_peak_fractions.tsv and age_fraction_contrast.tsv.
# From research/R run   Rscript 65_gst_scale/section_65gs19_fraction_checks.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
ratios <- read_scale("heldout_libraries.tsv")
released <- read_gst("age_table_summary.tsv")
released <- released[released$set=="all",]

# 1. The original age check used the geometric mean over library
# shares. A sum across regions can assign a unique-endpoint pair
# several times. Keep the corrected union fraction beside that value.
summaries <- ratios %>% filter(assignment!="outside_only") %>%
    mutate(age=ifelse(stage=="adult","adult","young")) %>% group_by(assignment,age,genotype) %>%
    summarise(n=n(),mean_log2=mean(FRiP),fraction=2^mean_log2,.groups="drop")
differences <- summaries %>% group_by(assignment,genotype) %>% summarise(
     adult_minus_young=mean_log2[age=="adult"]-mean_log2[age=="young"],.groups="drop")
print(differences)

# 2. Contrast the two age shifts, then place the raw ratio of the
# two adult-higher call counts alongside. These are different units.
# Without an external scale, subtracting one from the other would
# not yield a corrected number of biological age effects.
diagnostic <- differences %>% group_by(assignment) %>% summarise(
  ctrl_log2=adult_minus_young[genotype=="ctrl"],mut_log2=adult_minus_young[genotype=="mut"],
  difference_log2=mut_log2-ctrl_log2,ratio_of_peak_fractions=2^difference_log2,.groups="drop") %>%
  mutate(reported_adult_higher_ctrl=released$adult_higher[released$genotype=="ctrl"],
         reported_adult_higher_mut=released$adult_higher[released$genotype=="mut"],
         ratio_of_call_counts=reported_adult_higher_mut/reported_adult_higher_ctrl)
print(diagnostic,width=Inf)
write_precise(summaries,file.path(scale_tables,"age_peak_fractions.tsv"))
write_precise(diagnostic,file.path(scale_tables,"age_fraction_contrast.tsv"))
cat("Saved both age-specific fraction contrasts in",scale_tables,"\n")
