# 31_panels/historical/section_31q5_review_numbers.R
# Which numerical statements in the December internal review follow from the measurements?
# Unit    a tested cell, a placement comparison or one explicitly named example
# Inputs  31k replacement estimates, 31q1 recomputed historical cells, 31i–j placement results and 30g calls
# Outputs 31_panels/historical/staging/ workbook.tsv, placement.tsv and supporting display values
# Working directory research/R
# Rscript 31_panels/historical/section_31q5_review_numbers.R
# A historical readout. Subsequent loop choices and panel revisions
# remain separate in 31q1 and the current tested-set comparisons.

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
folder <- "31_panels/tables"
earlier <- "31_panels/historical"
out <- file.path(earlier,"staging")
cells <- fread(file.path(out,"overlap_versions.tsv"))[version=="dec19"]
estimates <- fread(file.path(folder,"comparisons.tsv"),na.strings="NA")
placements <- fread(file.path(folder,"same_support.tsv"))
keys <- c("panel","query","target")

# 31q5.1  Align all independent estimates to the original table order ----
# The workbook uses the displayed order of adult cells. Its early
# sheet iterates over columns first. Rejoin each historical statistic
# to rebuild the comparison from the independently replayed tests.
ordered <- rbind(cells[panel!="S1F"],cells[panel=="S1F"][order(col_j,row_i)])
x <- estimates[ordered,on=keys,which=TRUE]
stopifnot(!anyNA(x),!anyDuplicated(x),length(x)==nrow(estimates))
joined <- estimates[x]
joined[,c("archived_observed","archived_n_query","archived_log2OR","archived_z","archived_padj"):=
        .(ordered$observed,ordered$n_query,ordered$log2OR,ordered$z,ordered$padj)]
joined[,archived_test:=ifelse(ordered$engine=="spatial","Placement","Label")]
joined[,archived_unit_for_color:=ifelse(archived_test=="Placement","Base pairs","Intervals")]
joined[,archived_sign_disagrees:=archived_z*archived_log2OR<0]
joined[,selected_fraction:=hits/n]
joined[,other_fraction:=other_hits/others]
joined[,changed_sign:=archived_log2OR*log2OR<0]
direct <- with(joined,log2((hits+.5)*(others-other_hits+.5)/((other_hits+.5)*(n-hits+.5))))
stopifnot(max(abs(direct-joined$log2OR))<1e-9)
statistics <- c("hits","n","other_hits","others","log2OR","lo","hi")
setcolorder(joined,c(keys,"unit","hits","n","selected_fraction","other_hits","others","other_fraction","log2OR","lo","hi",
   "archived_observed","archived_n_query","archived_log2OR","archived_unit_for_color","archived_z",
   "archived_padj","archived_test","archived_sign_disagrees","changed_sign",paste0("finest_",statistics)))
print(joined[,.(n=.N,color_vs_test=sum(archived_sign_disagrees),color_vs_revised=sum(changed_sign)),
             by=.(panel,unit)])
write_precise(joined,file.path(out,"workbook.tsv"))
write_precise(placements,file.path(out,"placement.tsv"))

# 31q5.2  Keep all five focal examples and their own denominators ----
# The table uses the finest loop selection. The two prose examples
# ask about changing peak definitions at fixed loop selections.
finest <- joined[panel=="2E" & target=="loops_down" & query %in% c("DEG_down","K27ac_down","K119ub_up"),
    .(panel,query,target,definition="finest",hits=finest_hits,n=finest_n,other_hits=finest_other_hits,
      others=finest_others,estimate=finest_log2OR,low=finest_lo,high=finest_hi)]
same <- joined[(panel=="1C" & query=="K119ub_up" & target=="A_cmpt") |
               (panel=="2E" & query=="K27ac_up" & target=="loops_up"),
    .(panel,query,target,definition="same positions",hits,n,other_hits,others,estimate=log2OR,low=lo,high=hi)]
examples <- rbind(finest,same)
print(examples)
write_precise(examples,file.path(out,"review_examples.tsv"))

# 31q5.3  Compare the stated placement and selection populations ----
# Separate the incorrect prefix average, the legal four-mark
# placement and the legal H3K27ac-only alternative.
draws <- fread(file.path(earlier,"test_space.tsv"))
pool <- readRDS(file.path(earlier,"sets.rds"))$pool
geometry <- fread(file.path(folder,"acetylation_space.tsv"))
width <- fread(file.path(folder,"compared_with_cap.tsv"))[rule!="finest"]
selected <- fread(file.path(earlier,"support.tsv"))
mask <- fread(file.path(folder,"masking.tsv"))
september <- fread(file.path(folder,"september_2H.tsv"))
loop_calls <- fread("30_loops/tables/calls.tsv")
prior <- fread(file.path(earlier,"spatial_tests.tsv"))[mode=="fullpeak" & study=="loops"]
sim <- prior[placements,on=.(query,target)]
stopifnot(all(sim$observed==placements$archived_hits))
monte_carlo <- max(abs((sim$all_prefix_mean-sim$null_mean)/(sim$null_sd/100)))
metrics <- c(first_pink=cells[panel=="1C",sum(!sig)],second_pink=cells[panel=="2E",sum(!sig)],
             september_pink=sum(september$old_pink),september_matches=sum(september$old_pink==(september$july_padj>=.05)),
             pool=nrow(pool),trials=nrow(draws),inside=sum(draws$inside),placed=sum(draws$n),
             maximum_se=monte_carlo,common_sites=geometry$supported_n[1],common_hits=geometry$supported_hits[1],
             pooled=geometry[pool=="pooled",legal_mean],acetylated=geometry[pool=="K27ac",legal_mean],
             wrong_sign=sum(joined$archived_sign_disagrees & joined$archived_test=="Placement"),
             exact_loop_parents=selected[query=="loops_up",exact],loop_queries=selected[query=="loops_up",regions],
             unmatched_atac=selected[query=="ATAC_up",regions-overlap],unmatched_ub=selected[query=="K119ub_up",regions-overlap],
             adult_a=mask[target=="A_cmpt",extra_loss],adult_b=mask[target=="B_cmpt",extra_loss],
             uncapped_n=nrow(width),uncapped_signs=sum(width$cap_log2OR*width$log2OR<0),
             raw_sums=6L*loop_calls[rule=="historical",sum(n)])
print(metrics)
effects <- loop_calls[age=="adult" & rule %in% c("historical","finest","cluster"),
                     .(rule,n,up,down,calls=up+down)]
print(effects)
write_precise(data.table(metric=names(metrics),value=unname(metrics)),file.path(out,"review_counts.tsv"))
fwrite(effects,file.path(out,"review_calls.tsv"),sep="\t")
cat("Saved all comparison and report tables in",out,"\n")
