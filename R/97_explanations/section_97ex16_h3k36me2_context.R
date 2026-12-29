# 97_explanations/section_97ex16_h3k36me2_context.R
# Does H3K36me2 level give the same interaction as H3K36me2 change?
# Unit    One 25 kb bin in the earlier 34v1 regional population.
# Inputs  34v1 compact grid and 34x1 balance weights and support.
# Outputs 97_explanations/tables/k36_{ranks.tsv.gz,cells.tsv,
#         interactions.tsv,support.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex16_h3k36me2_context.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/quantile_bins.R")
out <- "97_explanations/tables"
prior <- "34_regional/tables"
regions <- read.delim(file.path(prior,"k36_minimal.tsv.gz"))
weights <- as.data.frame(readRDS(file.path(prior,"k36_balance_weights.rds")))
support <- read.delim(file.path(prior,"k36_balance_support.tsv"))
models <- c("sequence","history","changes","extended")

# 1. Here the CG endpoint is the *typed* sum M+H from the earlier
# release. The later total in 97ex11 includes untyped calls. Preserve
# every position in the earlier grid until applying an outcome mask.
# Compare high minus low H2AK119ub change at each extreme of K36.
ranks <- regions %>% transmute(chrom,start,typed=adult_total_response,CAC=all_CAC_diff,
   coverage=all_CAC_n,ub5=quantile_bins(adult_ub_response,5,FALSE),
   level5=quantile_bins(adult_k36me2_meanrank,5,FALSE),
   change5=quantile_bins(adult_k36me2_response,5,FALSE),
   ub3=quantile_bins(adult_ub_response,3,FALSE),level3=quantile_bins(adult_k36me2_meanrank,3,FALSE))
stopifnot(!anyDuplicated(ranks[c("chrom","start")]),all(is.finite(ranks$CAC)==(ranks$coverage>=50L)))
print(with(ranks,table(level5,ub5)))
write_precise(ranks,file.path(out,"k36_ranks.tsv.gz"))
arm <- function(k,u,n) {
  case_when(k==n & u==n~"HH",k==n & u==1~"HL",k==1 & u==n~"LH",k==1 & u==1~"LL")
}
# The first letter denotes K36, the second the ubiquitin change.
level <- ranks %>% mutate(arm=arm(level5,ub5,5),analysis="level_fifths",value=typed,weight=1)
change <- ranks %>% mutate(arm=arm(change5,ub5,5),analysis="change_fifths",value=typed,weight=1)
thirds <- ranks %>% mutate(arm=arm(level3,ub3,3),analysis="CAC_thirds",value=CAC,weight=1)
unweighted <- bind_rows(level,change,thirds) %>% filter(!is.na(arm))

# 2. Matching on additional measurements left too little overlap
# among extreme fifths. For the adjusted CAC comparison use extreme
# thirds throughout, starting with the unadjusted result on that grid.
# Keep zero-weight observations visible and exclude any missing CAC
# from both numerator and denominator of the applicable group.
attempts <- support %>% filter(mark=="pooled",.data$balance %in% .env$models)
print(attempts[c("n_quantiles","balance","status","ESS_HH","ESS_LL")])
write_precise(attempts,file.path(out,"k36_support.tsv"))
matched <- weights %>% filter(n_quantiles==3,mark=="pooled",.data$balance %in% .env$models) %>%
   left_join(ranks,by=c("chrom","start"),relationship="many-to-one") %>%
   mutate(analysis=paste0("CAC_",balance),value=CAC)
stopifnot(!anyNA(matched$ub3),all(matched$arm==arm(matched$level3,matched$ub3,3)),
         !anyDuplicated(matched[c("chrom","start","balance")]),
         setequal(matched$balance,attempts$balance[attempts$n_quantiles==3 & attempts$status=="ok"]))
cells <- bind_rows(unweighted,matched) %>%
  group_by(analysis,arm) %>% summarise(assigned=n(),positive=sum(weight>0),
     observed=sum(is.finite(value)),mass=sum(weight[is.finite(value)]),
     effective=mass^2/sum(weight[is.finite(value)]^2),
     points=weighted.mean(value,weight,na.rm=TRUE),.groups="drop")
print(cells)
write_precise(cells,file.path(out,"k36_cells.tsv"))

# 3. Subtract two H2AK119ub contrasts. The adjustment including
# concomitant responses changes the observations receiving weight.
differences <- cells %>% dplyr::select(analysis,arm,points) %>%
    tidyr::pivot_wider(names_from=arm,values_from=points) %>%
    mutate(high_K=HH-HL,low_K=LH-LL,interaction=high_K-low_K)
stopifnot(!anyNA(differences))
print(as.data.frame(differences))
write_precise(differences,file.path(out,"k36_interactions.tsv"))
cat("Saved the level, change and supported CAC contrasts in",out,"\n")
