# 28_redteam/section_28r06_width_and_density.R
# Does the gain follow H3K27ac density even at the same width or initial H2AK119ub?
# Unit    a preassigned activity group compared within mark and matched date
# Inputs  28r05 aligned count arrays, control acetylation, widths and sample depths
# Outputs 28_redteam/tables/claim2_decile_effects.tsv, claim2_width_density.tsv, claim2_ub_level_by_ac.tsv and assignments
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r06_width_and_density.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/element_shares.R")
out <- "28_redteam/tables"
panel <- readRDS(file.path(out,"element_panel.rds"))
elements <- panel$elements
by_length <- c("body_all","body_sub","body_mono","body_di","ring_all","ring_mono")

# 28r06.1  Start with the highest and lowest activity groups ----
# Total counts rise with width. The density comparison can place a
# small and strongly acetylated element in a higher decile.
low <- elements[ac_density_decile==1L,id]
high <- elements[ac_density_decile==10L,id]
print(cbind(low=share_effect(panel,low,marks["ub"]),high=share_effect(panel,high,marks["ub"])))
decile_effects <- function(mark,stratifier) {
  decile <- elements[[paste0(stratifier,"_decile")]]
  rbindlist(lapply(1:10,function(k) {
    ids <- elements$id[decile==k]
    dates <- lapply(by_length,function(label) share_effect(panel,ids,mark,label))
    all_dates <- dates[[1]]
    result <- data.table(table=paste(mark,"by control",stratifier,"decile"),decile=k,n=length(ids))
    result[,(by_length):=lapply(dates,mean)]
    result[,(paste0("body_all_",names(all_dates))):=as.list(all_dates)]
    result
  }))
}
all_marks <- lapply(marks,function(mark) {
  rbind(decile_effects(mark,"ac_cpm"),decile_effects(mark,"ac_density"))
})
comparisons <- rbindlist(all_marks,use.names=TRUE,fill=TRUE)
print(comparisons[decile %in% c(1L,10L),.(table,decile,body_all,body_mono,ring_mono)])
write_precise(comparisons,file.path(out,"claim2_decile_effects.tsv"))

# 28r06.2  Compare global density quintiles within each width tertile ----
# The eligibility minimum applies after crossing the two classifications.
widths <- elements[,.(n=.N),by=.(width_tertile,ac_density_quintile)]
print(widths[n<50L])
by_width <- elements[,{
  effect <- share_effect(panel,id,marks["ub"])
  .(n=.N,ub_effect=mean(effect),ub_min_date=min(effect),ub_max_date=max(effect))
},by=.(width_tertile,ac_density_quintile)][n>=50L]
print(by_width[ac_density_quintile %in% c(1L,5L)])
write_precise(by_width,file.path(out,"claim2_width_density.tsv"))

# 28r06.3  Choose a control H2AK119ub stratum on dates omitted from testing ----
# Rank ties in element file order. Select controls alone and divide
# incidence by depth and width before ranking. Only the held-out dates
# supply a genotype comparison.
A <- c("2023-09-27","2024-07-25")
B <- c("2024-01-03","2025-05-14")
initial_groups <- function(selection) {
  s <- panel$samples
  use <- which(s$mark==marks["ub"] & s$date %in% selection & s$genotype=="ctrl")
  level <- rowSums(panel$counts$body_all[,use,drop=FALSE])/sum(s$readable_all[use])/(elements$width/1000)
  ranks <- rank(level,ties.method="first")
  data.table(id=elements$id,split=paste(selection,collapse="|"),initial_share_per_kb=level,
      initial_rank=ranks,ctrl_ub_tertile=c("low","mid","high")[quantile_group(ranks,3)],
      ac_density_quintile=elements$ac_density_quintile)
}
selected <- rbind(initial_groups(A),initial_groups(B))
print(selected[id==elements$id[1]])
held_out <- selected[,{
  test_dates <- setdiff(c(A,B),strsplit(split,"|",fixed=TRUE)[[1L]])
  effect <- share_effect(panel,id,marks["ub"],dates=test_dates)
  .(n=.N,ub_effect_heldout=mean(effect))
},by=.(split,ctrl_ub_tertile,ac_density_quintile)]
print(held_out[n<50L])
admitted <- held_out[n>=50L]
summary_table <- admitted[,.(n=mean(n),ub=mean(ub_effect_heldout),
     lo=min(ub_effect_heldout),hi=max(ub_effect_heldout)),by=.(ctrl_ub_tertile,ac_density_quintile)]
print(summary_table[ac_density_quintile %in% c(1L,5L)])
write_precise(selected,file.path(out,"ub_selections.tsv.gz"))
write_precise(admitted,file.path(out,"claim2_ub_level_by_ac.tsv"))
write_precise(summary_table,file.path(out,"ub_held_out_summary.tsv"))
cat("Saved deciles, within-width comparisons and held-out effects in",out,"\n")
