# 39_trans/section_39w4b_selected_preferences.R
# Does the age difference for enhancer pairs also hold for gene pairs?
# Unit is one 100 kb contact comparison on raw or balanced maps.
# Inputs are the 37g lab effects and 39w4 estimates for the same mice.
# Outputs are 39_trans/tables/zhao/selected_preferences.tsv,
# selection_counts.tsv and preference_comparisons.tsv.
# Working directory is research/R
# Rscript 39_trans/section_39w4b_selected_preferences.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
folder <- "39_trans/tables/zhao"
effects <- fread("37_nuclear/tables/lab100_effects.tsv.gz",na.strings="NA")
estimates <- fread(file.path(folder,"contrasts.tsv"),na.strings="NA")
panels <- c(enh_to_enh="enhxenh",enh_to_gene="enhxgene",gene_to_gene="genexgene")
tests <- c(early="P13 mut vs ctrl",adult="adult mut vs ctrl",
           control_dev="ctrl adult vs P13",mutant_dev="mut adult vs P13",
           interaction="interaction")

# 1. The reviewer opened three directed panel comparisons after
# completing the independent calculation. Preserve all five effects
# per pair and the alternative map normalization on each one.
effects[,included:=study=="lab100" & metric=="preference" & contrast %in% names(panels)]
counts <- effects[, .N,by=.(study,scale,metric,included)]
print(counts[included==TRUE])
write_precise(counts,file.path(folder,"selection_counts.tsv"))
selected <- effects[included==TRUE,.(scale,metric,contrast,test,percent,
                                     percent_lo,percent_hi,allocation_fraction)]
stopifnot(!anyDuplicated(selected,by=c("scale","contrast","test")),
          all(selected$test %in% names(tests)))
print(selected[scale=="balanced" & contrast=="enh_to_gene"])
write_precise(selected,file.path(folder,"selected_preferences.tsv"))

# 2. Match each result to the independent 39w4 computation on the
# merged mask. Require the same direction, normalization and age test.
# Allocation fractions apply to genotype comparisons within age.
audit <- estimates[mask=="merged" & metric=="preference" & panel %in% panels,
    .(scale=fifelse(kind=="bal","balanced",kind),panel,comparison=contrast,
      audit_pct=pct,audit_lo=pct_lo,
      audit_hi=pct_hi,audit_p=allocation_p)]
selected[,panel:=unname(panels[contrast])]
selected[,comparison:=unname(tests[test])]
keys <- c("scale","panel","comparison")
links <- merge(selected,audit,by=keys,all=TRUE,sort=FALSE)
if(anyNA(links$percent) || anyNA(links$audit_pct) || anyDuplicated(links,by=keys)) {
    print(links[is.na(percent) | is.na(audit_pct) | duplicated(links,by=keys)])
    stop("Panel or effect missing from one calculation")
}
links[,difference:=audit_pct-percent]
links[,contains_zero:=percent_lo<=0 & percent_hi>=0]
print(links[test=="interaction",.(scale,contrast,percent,percent_lo,percent_hi,contains_zero)])
write_precise(links,file.path(folder,"preference_comparisons.tsv"))
cat(nrow(selected),"preference comparisons in",folder,"\n")
