# 65_gst_genes/section_65gg13b_compartment_changes.R
# Does a significant change in compartment score imply a change in its sign?
# Unit    A gene assigned a control PC1 value by the indicated laboratory analysis.
# Inputs  Laboratory compartment assignment and section 90 measurement tables.
# Outputs 65_gst_genes/tables/compartment_shift_sign_{records.tsv.gz,crosswalk.tsv},
#         compartment_definitions.tsv, mediation_algebra.tsv and mediation_paths.tsv.
# From research/R run
# Rscript 65_gst_genes/section_65gg13b_compartment_changes.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
shifts <- read_lab("compartment_gene_assignment.tsv")
gradient <- read_lab("90_per_gene_pc1_assignment.tsv")
minimum <- .3
stopifnot(!anyDuplicated(shifts$gene_name),!anyDuplicated(gradient$Gene_Name))

# 1. Significant PC1 shifts used a minimum absolute difference. A
# crossing instead requires a change of sign. Assign an exact zero to
# B, as in the historical definition of the control compartment.
state <- function(x) ifelse(x>0,"A","B")
d <- shifts %>% mutate(mut_pc1=mean_ctrl_pc1+difference,
       point_state=paste0(state(mean_ctrl_pc1),"→",state(mut_pc1)),
       difference_threshold=adj_pvalue<threshold & abs(difference)>minimum,
       total_diff=mc_diff+hmc_diff,
       direction=case_when(!difference_threshold ~ "stable",difference<0 ~ "negative",TRUE ~ "positive"),
       crossed=state(mean_ctrl_pc1)!=state(mut_pc1))
stopifnot(all(d$difference_threshold==(d$shift!="Stable")))
print(with(d,table(shift,point_state)))
print(filter(d,mut_pc1==0))
crosswalk <- d %>% group_by(legacy_group=shift,actual_sign_state=point_state) %>%
   summarise(n=n(),mean_mc_pp=100*mean(mc_diff),mean_hmc_pp=100*mean(hmc_diff),
      mean_total_pp=100*mean(total_diff),fraction_sig_pc1_diff=mean(difference_threshold),.groups="drop")
write_precise(d,file.path(gene_out,"compartment_shift_sign_records.tsv.gz"))
write_precise(crosswalk,file.path(gene_out,"compartment_shift_sign_crosswalk.tsv"))
describe <- function(mask,label) {
  y <- d[mask,]
  data.frame(label,n=nrow(y),mean_mc_pp=100*mean(y$mc_diff),mean_hmc_pp=100*mean(y$hmc_diff),
             mean_total_pp=100*mean(y$total_diff))
}
comparison <- bind_rows(describe(d$direction=="negative","significant negative"),
   describe(d$direction=="negative" & d$crossed,"significant negative and A to B"),
   describe(d$point_state=="A→B","all A to B"),
   describe(d$direction=="positive","significant positive"),
   describe(d$direction=="positive" & d$crossed,"significant positive and B to A"),
   describe(d$point_state=="B→A","all B to A"))
print(comparison)
write_precise(comparison,file.path(gene_out,"compartment_definitions.tsv"))

# 2. The historical mediation fractions exchange the roles of M and H.
# Inspect the path coefficients before simplifying them algebraically.
# Positive changes here always refer to higher mutant measurements.
X <- gradient$mean_ctrl_pc1
M <- gradient$mc_diff
H <- gradient$hmc_diff
stopifnot(all(is.finite(c(X,M,H))))
path <- function(mediator,outcome,label) {
  a <- coef(lm(mediator~X))[2]
  b <- coef(lm(outcome~X+mediator))[3]
  total <- coef(lm(outcome~X))[2]
  data.frame(label,first=a,second=b,total,indirect=a*b,proportion=a*b/total,row.names=NULL)
}
models <- rbind(path(H,M,"H before M"),path(M,H,"M before H"))
print(models)
write_precise(models,file.path(gene_out,"mediation_paths.tsv"))

# 3. Three correlations determine both fractions. Their ratio reduces
# to a function of only the two associations with the control score.
# These data alone cannot rank pathways or determine their order.
r_m <- cor(X,M)
r_h <- cor(X,H)
shared <- cor(M,H)-r_m*r_h
tet <- r_h*shared/((1-r_h^2)*r_m)
dnmt <- r_m*shared/((1-r_m^2)*r_h)
ratio <- (r_h^2/(1-r_h^2))/(r_m^2/(1-r_m^2))
stopifnot(max(abs(c(tet,dnmt)-models$proportion))<1e-12,abs(tet/dnmt-ratio)<1e-12)
result <- data.frame(n=length(X),r_pc1_M=r_m,r_pc1_H=r_h,r_M_H=cor(M,H),
           pc1_beta_M=cov(X,M)/var(X),pc1_beta_H=cov(X,H)/var(X),
           H_as_mediator_fraction=tet,M_as_mediator_fraction=dnmt,
           ratio_of_reported_mediation_fractions=tet/dnmt,ratio_from_pc1_correlations_only=ratio)
print(result)
write_precise(result,file.path(gene_out,"mediation_algebra.tsv"))
cat("Saved",nrow(d),"assignments and two representations of the same fractions in",gene_out,"\n")
