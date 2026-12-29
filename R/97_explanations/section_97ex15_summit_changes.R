# 97_explanations/section_97ex15_summit_changes.R
# Do early chromatin and DNA measurements at the RING1B summits agree?
# Unit    One RING1B gain summit or one chromatin library in the
#         early-only low-modification group. This differs from 97ex04.
# Inputs  44g control assignments, 46k held DNA, 44m per-library signals.
# Outputs 97_explanations/tables/summit_{eligibility.tsv.gz,levels.tsv,
#         contrasts.tsv,libraries.tsv,chromatin.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex15_summit_changes.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
valleys <- "44_valleys/tables"
states <- readRDS(file.path(valleys,"fate_assignments.rds"))
measure <- readRDS("46_ring_dna/tables/properties.rds")
chromatin <- read.delim(file.path(valleys,"base_raw_libraries.tsv.gz"))
cutoff <- 30L
marks <- c("H3K27me3_early","H3K27me3_late","H3K4me3_late","ATAC_late")
unpaired <- "SRR37101533"

# 1. A summit can leave the low-modification region in adulthood
# while other nearby bases remain low. Both possibilities belong in
# the early-only group. Preserve the other fates as exclusions.
tag <- c("panel","row","chrom","center")
ring <- measure %>% filter(panel=="ring",ring_direction=="gain") %>%
     dplyr::select(all_of(tag),matches("^core_(P12|adult)_total_B[12]_[cd]$"))
classified <- states %>% filter(cut==cutoff,panel=="ring") %>%
   inner_join(ring,by=tag,relationship="many-to-one") %>%
   mutate(selected=young_region>=0 & old_region<0)
stopifnot(!anyDuplicated(classified[c(tag,"early","late")]),
          all(classified$selected==(classified$state %in% c("retained_part","no_remnant"))),
          all(table(classified$early,classified$late)==nrow(ring)))
print(count(classified,early,late,selected))
write_precise(classified,file.path(out,"summit_eligibility.tsv.gz"))

# 2. Evaluate DNA in the unused P12 suffix or adult batch. At each
# summit the 401 bp core is centered on the summit itself. Columns
# ending in d are the original mutant-minus-control differences.
levels <- classified %>% filter(selected) %>%
  mutate(P12_ctrl=if_else(early==1L,core_P12_total_B2_c,core_P12_total_B1_c),
         P12=if_else(early==1L,core_P12_total_B2_d,core_P12_total_B1_d),
         adult_ctrl=if_else(late==1L,core_adult_total_B2_c,core_adult_total_B1_c),
         adult=if_else(late==1L,core_adult_total_B2_d,core_adult_total_B1_d),
         P12_mut=P12_ctrl+P12,adult_mut=adult_ctrl+adult) %>%
  group_by(early,late) %>% summarise(n=n(),
    across(c(P12_ctrl,P12_mut,adult_ctrl,adult_mut,P12,adult),mean),.groups="drop")
print(levels)
contrasts <- levels %>% summarise(P12=mean(P12),adult=mean(adult),age_interaction=adult-P12)
print(contrasts)
write_precise(levels,file.path(out,"summit_levels.tsv"))
write_precise(contrasts,file.path(out,"summit_contrasts.tsv"))

# 3. Separate the library-size contrast within ±500 bp from
# enrichment relative to the flanks (501–2,000 bp on each side).
# The fourth H3K4me3 control has no matched mutant for its date.
candidates <- chromatin %>% filter(assay %in% marks,model=="observed",window=="near",
       filter=="unique",statistic %in% c("rate_gain","enrich_gain")) %>%
       mutate(included=sample!=unpaired)
print(filter(candidates,!included))
write_precise(candidates,file.path(out,"summit_libraries.tsv"))
estimates <- candidates %>% filter(included) %>% group_by(assay,statistic) %>%
  group_modify(function(d,key) {
    stopifnot(all(table(d$collection,d$gt)[,1]==table(d$collection,d$gt)[,2]))
    d$mutant <- as.integer(d$gt=="mut")
    fit <- lm(value~factor(collection)+mutant,data=d)
    ci <- confint(fit,"mutant")
    data.frame(controls=sum(d$gt=="ctrl"),mutants=sum(d$gt=="mut"),
               difference=unname(coef(fit)["mutant"]),lo=ci[1,1],hi=ci[1,2])
  }) %>% ungroup()
print(estimates)
write_precise(estimates,file.path(out,"summit_chromatin.tsv"))
cat("Saved 401 bp DNA changes and 1,001 bp histone and ATAC contrasts in",out,"\n")
