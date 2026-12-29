# 70_purkinje/section_70e_coverage_threshold.R
# Can changing only record density produce an apparent loss of the entire H share?
# Unit: a shared gene symbol. Compare chrX-inclusive text to autosomal track sums.
# Inputs: 70b unrounded gene and coverage measurements, 70d decimal-matched join.
# Outputs: 70_purkinje/tables/{floor,coverage,floor_counts,first_floor}.tsv,
# floor_by_gene.rds, precision_ties.tsv.gz, and historical/legacy_remade.tsv.gz
# Working directory: research/R
# Rscript 70_purkinje/section_70e_coverage_threshold.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/decimal_input.R")
root <- "70_purkinje"
tables <- file.path(root,"tables")
historical <- file.path(root,"historical")
cutoff <- .01
numerical_tie <- 1e-12
auto <- paste0("chr",1:19)
# Preserve both historical handoffs. Read the 17-digit R export at
# full precision before reconstructing the shorter source interchange.
joined <- tsv_decimal(file.path(historical,"binary64/matched_genes.tsv"))
rounded <- tsv_decimal(file.path(historical,"tet_ko_gene_signal.tsv"))
pd <- reticulate::import("pandas",convert=FALSE)
body <- reticulate::py_to_r(pd$read_csv(file.path(tables,"body_signals.tsv.gz"),sep="\t",float_precision="round_trip"))
grid <- read.delim(file.path(tables,"grid.tsv"))

# 1. Apply the original symbol join. Check the intervals it conflates.
# For the exact audit use all remade autosomal measurements, preserving
# the text readback used for the historical sensitivity calculations.
old <- inner_join(joined,rounded,by="gene",suffix=c("_b","_t"),relationship="one-to-one")
stopifnot(nrow(old)==nrow(joined),all(old$delta_ratio_tet_b==old$delta_ratio_tet_t))
print(table(old$start_b-old$start_t))
print(table(old$end_b-old$end_t))
remade <- rounded %>% filter(chr %in% auto) %>%
  inner_join(select(body,gene,chr,start,end,n_wt,n_ko,starts_with("re_")),
        by=c("gene","chr","start","end"),relationship="one-to-one")
write_precise(remade,file.path(historical,"legacy_remade.tsv.gz"))
exact <- inner_join(reparse_decimal(remade),joined,by="gene",suffix=c("_t","_b"),relationship="one-to-one")
print(t(select(filter(exact,gene=="Lypla1"),n_wt,n_ko,starts_with("re_"))))

# 2. Count positive source values behind an apparent zero. A small
# modification sum divided by gene length can trigger the floor even
# when the fraction among measured bases is appreciable.
inspect_floor <- function(d,prefix,scope) {
  wt <- d[[paste0(prefix,"ratio_wt")]]
  wt_h <- d[[paste0(prefix,"hmc_wt")]]
  ko_h <- d[[paste0(prefix,"hmc_ko")]]
  ko_m <- d[[paste0(prefix,"mc_ko")]]
  complete <- d$relative_delta_tet== -1
  data.frame(scope,total=nrow(d),relative_minus_one=sum(complete),
         positive_H=sum(complete & ko_h>0),positive_H_below_floor=sum(complete & ko_h>0 & ko_h+ko_m<cutoff),
         wt_zero=sum(wt==0),wt_positive_H=sum(wt==0 & wt_h>0),
         loss_median=median(d$delta_ratio_tet_b[complete]),median=median(d$delta_ratio_tet_b),
         rho=cor(d$delta_ratio_tet_b,d$delta_ratio_bap1,method="spearman"))
}
counts <- bind_rows(inspect_floor(old,"","original"),inspect_floor(exact,"re_","autosomes_exact"))
print(counts)
write_precise(counts,file.path(tables,"floor_counts.tsv"))

# 3. For the counterfactual hold both WT fractions fixed and scale
# their sum by the knockout-to-WT ratio of measured strand counts.
# A missing or subthreshold predicted count gives zero under the
# earlier rule. A ratio without a defined denominator remains missing
# in the unfloored comparison.
share_choices <- function(d,prefix,autosomal=FALSE) {
  mw <- d[[paste0(prefix,"mc_wt")]]
  hw <- d[[paste0(prefix,"hmc_wt")]]
  mk <- d[[paste0(prefix,"mc_ko")]]
  hk <- d[[paste0(prefix,"hmc_ko")]]
  wt <- d[[paste0(prefix,"ratio_wt")]]
  ko <- d[[paste0(prefix,"ratio_ko")]]
  cw <- hw/(hw+mw)
  ck <- hk/(hk+mk)
  choices <- list(ratio_columns=data.frame(wt,ko),without_floor=data.frame(wt=cw,ko=ck))
  if (autosomal) {
    width <- d$end_t-d$start_t+1L
    per_call <- function(ratio,total,n) {
      low <- total*width/n<cutoff
      ratio[which(low)] <- 0
      ratio
    }
    choices$per_called_cytosine_floor <- data.frame(wt=per_call(cw,hw+mw,d$n_wt),ko=per_call(ck,hk+mk,d$n_ko))
    density <- (hw+mw)*d$n_ko/d$n_wt
    # The first diagnostic left two 0/0 records unclassified.
    first <- cw
    first[which(density<cutoff)] <- 0
    choices$first_density <- data.frame(wt,ko=first)
    choices$WT_scaled_to_TKO_density <- data.frame(wt,ko=ifelse(!is.na(density) & density>=cutoff,cw,0))
    for (limit in c(.001,.002,.005,.01)) {
      choices[[paste0("bp_floor_",limit)]] <- data.frame(
        wt=ifelse(hw+mw<limit,0,cw),ko=ifelse(hk+mk<limit,0,ck))
    }
  }
  choices
}

# 4. Separating exact numerical ties matters when the simulated
# change should be zero by construction. Compare the two histories
# without treating a tiny roundoff residual as a directional response.
evaluate_choice <- function(d,rates,scope,spec,ties=TRUE) {
  keep <- is.finite(rates$wt) & is.finite(rates$ko)
  delta <- rates$ko-rates$wt
  if (ties) delta[which(abs(delta)<numerical_tie)] <- 0
  rel <- delta/pmax(rates$wt,.01)
  estimate <- data.frame(scope,spec,total=nrow(d),measured=sum(keep),pos=sum(delta[keep]>0),
        neg=sum(delta[keep]<0),wt_zero=sum(rates$wt[keep]==0),tk_zero=sum(rates$ko[keep]==0),
        rel_equal_neg1=sum(rel[keep]== -1),med_diff=median(delta[keep]),med_rel=median(rel[keep]),
        rho_abs=cor(d$delta_ratio_bap1[keep],delta[keep],method="spearman"),
        rho_rel=cor(d$relative_delta_bap1[keep],rel[keep],method="spearman"))
  list(estimate=estimate,values=data.frame(gene=d$gene,rates,keep,delta,rel))
}
original <- share_choices(old,"")
autos <- share_choices(exact,"re_",TRUE)
early <- evaluate_choice(exact,autos$first_density,"autosomes_exact","WT_scaled_to_TKO_density",FALSE)
autos$first_density <- NULL
estimates <- list()
for (name in names(original)) estimates[[paste("original",name)]] <-
  evaluate_choice(old,original[[name]],"original",name)
for (name in names(autos)) estimates[[paste("autosomes_exact",name)]] <-
  evaluate_choice(exact,autos[[name]],"autosomes_exact",name)
revised <- estimates[["autosomes_exact WT_scaled_to_TKO_density"]]
diagnostic <- data.frame(gene=exact$gene,n_wt=exact$n_wt,n_ko=exact$n_ko,
   initial=early$values$delta,after=revised$values$delta,retained_before=early$values$keep,
   retained_after=revised$values$keep)
different <- filter(diagnostic,retained_before!=retained_after | initial!=after)
print(early$estimate)
print(revised$estimate)
write_precise(early$estimate,file.path(tables,"first_floor.tsv"))
write_precise(different,file.path(tables,"precision_ties.tsv.gz"))
summary <- bind_rows(lapply(estimates,"[[","estimate"))
saveRDS(lapply(estimates,"[[","values"),file.path(tables,"floor_by_gene.rds"))
write_precise(summary,file.path(tables,"floor.tsv"))
print(summary)

# 5. A track's number of strand positions is a different quantity
# from read depth. Summarize each age with that denominator.
coverage <- grid %>% group_by(age) %>%
  summarise(dyads=sum(records)-sum(n_both),both=sum(n_both),off_ref=sum(n_off),
      common_strands=sum(n_strands_common),common_dyads=sum(n_dyads_common),
      both_common=sum(n_dyads_both),m=weighted.mean(mean_m,records),h=weighted.mean(mean_h,records),
      h_one=sum(n_h_one)/sum(records),at_vertex=sum(n_vertices)/sum(records),records=sum(records))
print(coverage)
write_precise(coverage,file.path(tables,"coverage.tsv"))
cat(nrow(different),"changed density diagnostics. Saved results in",tables,"\n")
