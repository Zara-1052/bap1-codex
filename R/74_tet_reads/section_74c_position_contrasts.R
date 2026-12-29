# 74_tet_reads/section_74c_position_contrasts.R
# Do the six raw channels agree on an adult TKO difference at identical CpGs?
# Unit: an observed strand or dyad with equal weight per position.
# Inputs: 74b position sums and 72a autosome draws.
# Outputs: 74_tet_reads/tables/position_contrasts.tsv.gz, comparison_groups.tsv,
# position_eligibility.tsv.gz and core_draws.rds
# Working directory: research/R
# Rscript 74_tet_reads/section_74c_position_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("74_tet_reads/paired_contrasts.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
sums <- direct_sums("position")
draws <- rbind(observed=rep(1,19L),pc_draws())
comparisons <- comparison_groups()
write_precise(comparisons,file.path(direct_tables,"comparison_groups.tsv"))

# 1. Start with identical R1 dyads at PC-late centers. Every
# channel in this comparison has the same denominator. Compare BS
# and OxBS separately before subtracting the two differences.
core <- filter(sums,group=="pc_late",window=="core",support=="dyad6",mode=="r1")
print(head(core[c("chrom","reference","n",pc_channels)]))
rates <- 100*colSums(core[pc_channels])/sum(core$n)
print(rates)
m <- rates["tkOx"]-mean(rates[c("wt1Ox","wt2Ox")])
s <- rates["tkBs"]-mean(rates[c("wt1Bs","wt2Bs")])
cat("TKO minus mean WT in points. M",m,"S",s,"H",s-m,"\n")
estimate <- same_positions(core,draws)
print(direct_interval(estimate))
stopifnot(abs(s-m-estimate$values[1,"vs_mean h"])<1e-9)
saveRDS(estimate,file.path(direct_tables,"core_draws.rds"))

# 2. Check how often each rule fails. Cases with at least one
# observed position retain point estimates. Intervals require 50
# positions, ten chromosomes and a finite value in every draw.
coverage <- sums %>% group_by(mode,support,group,window) %>%
      summarise(blocks=sum(.data$n>0),n=sum(n),.groups="drop")
print(filter(coverage,mode=="r1",group=="pc_late"))
write_precise(coverage,file.path(direct_tables,"position_eligibility.tsv.gz"))

# 3. Repeat the position comparison within each read policy.
# The strand version requires the same orientation across runs.
# Four-channel variants use one WT pair or pool WT read counts.
profiles <- function(rows) {
  panels <- list()
  for (x in split(rows,list(rows$group,rows$window),drop=TRUE)) {
    fit <- same_positions(x,draws)
    if (!is.null(fit)) panels[[x$group[1]]][[x$window[1]]] <- fit
  }
  compare_panels(panels,comparisons)
}
results <- list()
for (part in split(sums,list(sums$mode,sums$support),drop=TRUE)) {
  mode <- part$mode[1]
  rule <- part$support[1]
  result <- profiles(part)
  results[[paste(mode,rule)]] <- data.frame(mode,kind="position",support=rule,result)
}
effects <- bind_rows(results)
print(filter(effects,group=="pc_late",mark=="h",support=="dyad6",
      mode=="r1",subtract=="none"))
print(filter(effects,group=="paired_strong_loss",subtract=="paired_weak_loss",
      mark=="h",mode=="r1",contrast %in% c("vs_mean","vs_comparator")))
write_precise(effects,file.path(direct_tables,"position_contrasts.tsv.gz"))
cat(nrow(effects),"position estimates in",direct_tables,"\n")
