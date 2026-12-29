# Rscript verification/external/check_96mc0104.R
# Counts and categorical labels are exact. The R-to-Python 81h sum
# tolerance is 1e-10 percentage points. For saved decimal handoffs
# use the 13-digit (6e-13 relative) or 8-digit (6e-8) printing bounds.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
root <- "96_matched_centers/tables"
fetch <- function(stem) read_tsv(file.path(root,paste0(stem,".tsv")))
old <- "../investigations/discordance/results"
fetch_old <- function(file) read_tsv(file.path(old,paste0(file,".tsv")))
checks <- list()
prior <- fetch_old("matched_summary") %>% filter(comparison=="raw_U",mask=="windows",zone=="core")
levels <- fetch("levels")
for (age in c("P12","adult")) for (s in c("c","m")) {
    ref <- prior[c("group",paste(age,c("M","H","T"),s,sep="_"))]
    names(ref) <- c("group","M","H","T")
    candidate <- levels[levels$stage==age & levels$code==s,names(ref)]
    checks[[paste(age,s)]] <- compare_tables(candidate,ref,paste(age,s),"group",c("M","H","T"),atol=1e-10)
}
checks$diff <- compare_tables(select(fetch("center_changes"),-untyped),
           select(prior,group,M=adult_M,H=adult_H,T=adult_T,CAC), "center effects","group",
           c("M","H","T","CAC"),atol=1e-10)
signals <- fetch("chromatin_by_group")
reference <- fetch_old("context_frozen") %>% filter(comparison=="raw_U",field %in% signals$field) %>%
    group_by(group,field) %>% summarise(value=mean(value),assignments=n(),.groups="drop")
checks$marks <- compare_tables(signals,reference,"chromatin",c("group","field"),"value",atol=1e-12)

summary <- read_tsv("../synthesis/data/position.tsv") %>% filter(panel=="A") %>%
    transmute(group=comparison,zone,estimate=effect,pool_lo,pool_hi,genomic_lo=lo,genomic_hi=hi)
plot <- fetch("drawing_intervals")
checks$limits <- compare_tables(plot[names(summary)],summary,"spatial changes", c("group","zone"),
                               names(summary)[-c(1,2)],atol=1e-9,rtol=6e-8)
gene <- fetch("drawing_long_genes")
ref <- fetch_old("composition") %>% filter(unit=="genes",group=="long_clear",metric %in% gene$metric)
checks$gene <- compare_tables(gene,ref,"long genes","metric",names(ref)[5+1:7],rtol=6e-10,atol=1e-12)
probe <- fetch("probe_width")
known <- read_tsv("../investigations/noncg/results/combined_prevalence.tsv") %>%
    filter(threshold_pp==0,context=="CAC",subset %in% probe$subset) %>%
    select(subset,group,n_input,n_with_sites,n_sites,n_increase,n_decrease,n_within)
checks$probe <- compare_tables(probe[names(known)],known,"probe widths",c("subset","group"))
geography <- fetch("regional_correlations")
s <- filter(geography,method=="spearman")
old_ranks <- fetch_old("map_rho") %>% filter(unit=="25kb",predictor %in% s$predictor,outcome %in% s$outcome) %>%
    select(predictor,outcome,regions=n,correlation=rho)
checks$regional <- compare_tables(s[names(old_ranks)],old_ranks,"rank matrix",c("predictor","outcome"),
                                  "correlation",atol=1e-13)
external <- "../reviews/synthesis_region_check/results"
r <- read_tsv(file.path(external,"response_rank.tsv")) %>%
    filter(population=="all",female_CG=="F",predictor1=="emseq_CAC",predictor2=="P13_change",second_outcome=="share")
stopifnot(nrow(r)==1)
pearson <- filter(geography,method=="pearson")
rr <- data.frame(predictor=rep(c(r$predictor1,r$predictor2),each=2),
                 outcome=c("F_T","F_share"),regions=r$bins,
                 correlation=c(r$r1_total,r$r1_second,r$r2_total,r$r2_second))
checks$linear <- compare_tables(pearson[names(rr)],rr,"linear matrix",c("predictor","outcome"),
                               "correlation",atol=1e-12)
top <- fetch("tail_means")
expected <- read_tsv(file.path(external,"quantile_means.tsv")) %>%
    filter(exposure=="emseq_CAC",low_percent==99,outcome %in% names(top)) %>% select(n,outcome,mean_y) %>%
    tidyr::pivot_wider(names_from=outcome,values_from=mean_y)
checks$tail <- compare_tables(top[names(expected)],expected,"top one percent",
                   numeric_fields = setdiff(names(expected),"n"),atol=1e-10)
save_comparison(do.call(rbind,checks),"verification/external/96mc0104.tsv")
