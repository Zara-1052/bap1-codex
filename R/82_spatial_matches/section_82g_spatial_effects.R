# 82_spatial_matches/section_82g_spatial_effects.R
# Is an acetylation loss associated with more modified CG in the center or the flanks?
# Unit: a matched response or difference, with an explicit band and DNA outcome.
# Inputs: 82f held-pool profiles, 81h transferred means.
# Outputs: 82_spatial_matches/tables/{effects.tsv.gz,previous_comparison.tsv}
# Working directory: research/R
# Rscript 82_spatial_matches/section_82g_spatial_effects.R

suppressPackageStartupMessages(library(dplyr))
source("82_spatial_matches/spatial_contrasts.R")
data.table::setDTthreads(1L)
profiles <- readRDS(file.path(match_tables,"assigned_profiles.rds"))
earlier <- read.delim("81_joint_sites/tables/matched_summary.tsv")
main <- filter(profiles,mask=="main",spec=="group",model=="control")

# 1. The A group loses acetylation with little ubiquitin change.
# Compare it with neither. Then repeat the same question against
# the background of a ubiquitin rise, using both minus U.
center <- filter(main,zone=="core",metric=="adult_T",omit==0L)
print(center)
point <- setNames(rowMeans(center[measured_pairs]),center$group)
no_ub <- point[["A"]]-point[["neither"]]
with_ub <- point[["both"]]-point[["U"]]
print(c(A_vs_neither=no_ub,both_vs_U=with_ub,interaction=with_ub-no_ub))

# 2. Carry the signed differences through every omission before the
# interval. All observations on the same chromosome disappear together.
effects <- compare_all(profiles)
reported <- effects %>% filter(mask=="main",spec=="group",model=="control",
             comparison %in% c("A_vs_neither","both_vs_U","U_vs_neither","both_vs_A","interaction"),
             zone %in% c("core","mid","outer"),outcome %in% c("adult_T","CAC"))
print(select(reported,comparison,zone,outcome,effect,genome_lo,genome_hi,pool_lo,pool_hi))
stopifnot(!anyDuplicated(effects[c(model_keys,"comparison","zone","outcome")]))
write_precise(effects,file.path(match_tables,"effects.tsv.gz"))

# 3. For the earlier matches, compare selecting the evaluation pairs
# from the profiles with selecting the right columns at input in 81h.
prior <- filter(earlier,mask=="windows")
cross <- bind_rows(lapply(c("P12_T","adult_T","adult_H","adult_share","CAC"),function(field) {
  data.frame(comparison=prior$group,spec=prior$comparison,zone=prior$zone,
             outcome=field,previous=prior[[field]])
}))
check <- filter(effects,mask=="windows") %>% select(comparison,spec,zone,outcome,effect)
agreement <- left_join(cross,check,by=c("comparison","spec","zone","outcome"),relationship="one-to-one")
agreement$shift <- agreement$effect-agreement$previous
stopifnot(max(abs(agreement$shift))<1e-6)
write_precise(agreement,file.path(match_tables,"previous_comparison.tsv"))
cat(nrow(effects),"contrasts and",nrow(agreement),"earlier measurements checked in",match_tables,"\n")
