# 54_tissue/section_54d_tissue_effects.R
# Are the effects of the three Dnmt3a perturbations shared between materials?
# Unit: a within-window slope or mean level and its chromosome interval.
# Inputs: 54c tissue and tissue_ends chromosome cross-products.
# Outputs: 54_tissue/tables/tissue_{effects,observed,support}.tsv.gz,
# tissue_unsupported.tsv and tissue_endpoint_*.tsv.gz
# Working directory: research/R
# Rscript 54_tissue/section_54d_tissue_effects.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/external_effects.R")
root <- "54_tissue"
tables <- file.path(root,"tables")
main <- read_moment_panel("tissue",root)
data.table::setDTthreads(1L)

# 1. Start with the same positions observed across all 16 Gu libraries.
# Average the two WT columns, subtract from each two-library perturbation.
# A coefficient on the sorted minus whole response uses the same weights.
selected <- main$sets[["gu primary difference all"]]
trial <- omit_chromosomes(main,selected)
stopifnot(trial$adequate)
coefs <- coefficient_array(trial)
wt <- (coefs[,1,1,1]+coefs[,2,1,1])/2
a1 <- (coefs[,3,1,1]+coefs[,4,1,1])/2-wt
print(head(data.frame(wt,a1)))
fits <- analyze_panel(main,pools=NULL)
save_estimates(fits,"tissue",tables)
print(fits$unsupported)

# 2. A difference of genotype contrasts must agree with the contrast
# of paired tissue differences. The jackknife interval comes from
# deleting the same chromosome on both sides.
compare <- fits$effects %>% filter(spec %in% c("whole_joint","sorted_joint","difference")) %>%
  select(group,model,feature,effect,spec,value) %>%
  tidyr::pivot_wider(names_from=spec,values_from=value) %>%
  mutate(residual=sorted_joint-whole_joint-difference)
stopifnot(max(abs(compare$residual))<1e-8)
print(compare %>% filter(group %in% c("all","gain","gain_both"),
                     effect %in% c("Gu_WT","Gu_a1","Gu_a2","Gu_a1dN"),
                     model=="level" | (model=="common" & feature=="TM")),n=30)

# 3. The P20 gene-end sensitivity affects only the low and high
# fifths. Distinguish a changed estimate from an absent comparison.
extended <- analyze_panel(read_moment_panel("tissue_ends",root),pools=NULL)
extended$effects$group <- sub("_restored$","",extended$effects$group)
key <- c(identity_terms,"model","feature","effect","outcome")
old <- filter(fits$effects,group %in% c("P20_low","P20_high"))
both <- inner_join(old,extended$effects,by=key,suffix=c("_old","_new"),relationship="one-to-one") %>%
  mutate(change=value_new-value_old,sign_change=sign(value_new)!=sign(value_old),
         interval_change=(lo_new>0)!=(lo_old>0) | (hi_new<0)!=(hi_old<0))
unshared <- bind_rows(before=anti_join(old,extended$effects,by=key),
                      after=anti_join(extended$effects,old,by=key),.id="definition")
print(both %>% group_by(spec) %>% summarise(n=n(),signs=sum(sign_change),
            intervals=sum(interval_change),largest=max(abs(change))))
write_precise(both,file.path(tables,"tissue_endpoint_effects.tsv.gz"))
write_precise(unshared,file.path(tables,"tissue_endpoint_unshared.tsv.gz"))
cat(nrow(both),"common and",nrow(unshared),"unshared estimates in",tables,"\n")
