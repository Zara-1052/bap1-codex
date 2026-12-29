# 97_rna_discussion/section_97r09_apparent_tet_loss.R
# Did the separate Tet knockout comparison really measure zero 5hmCG?
# Unit    A gene symbol common to the Purkinje and Bap1 tables, including X.
# Inputs  70j historical symbol join and 70b unrounded autosomal track sums.
# Outputs 97_rna_discussion/tables/tko_{losses.tsv.gz,counts.tsv,boundary.tsv}.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r09_apparent_tet_loss.R

source("shared/precision.R")
input <- "70_purkinje/tables"
out <- "97_rna_discussion/tables"
joined <- read.delim(file.path(input,"denominator_join.tsv.gz"))
unrounded <- read.delim(file.path(input,"body_signals.tsv.gz"))
floor_signal <- .01
floor_share <- .01

# 1. The older Section 26 comparison first set the share to zero if
# the sum of H and M per gene base fell below .01. Its reported relative
# change subsequently divided by a WT share bounded below by .01.
stopifnot(!anyDuplicated(joined$gene))
relative <- joined$delta_ratio_tet/pmax(joined$ratio_wt,floor_share)
apparent <- relative== -1
selected <- joined[apparent,]
selected$positive_H <- selected$hmc_ko>0
selected$printed_sum <- selected$mc_ko+selected$hmc_ko
selected$below_in_print <- selected$printed_sum<floor_signal
stopifnot(all(selected$ratio_ko==0),all(apparent==joined$loss))
print(table(selected$positive_H,selected$below_in_print))
print(head(selected[c("gene","chr","ratio_wt","ratio_ko","hmc_ko","printed_sum")]))

# 2. The displayed density can be at the cutoff while the original
# unrounded sum was smaller. Rejoin that specific interval on both ends
# of the Purkinje record before judging which rule actually applied.
key <- function(x) paste(x$gene,x$chr,x$start,x$end,sep="/")
edge <- selected[selected$positive_H & !selected$below_in_print,]
j <- match(key(edge),key(unrounded))
if (anyNA(j)) {
  print(edge[is.na(j),])
  stop("Missing unrounded comparison")
}
boundary <- data.frame(edge[c("gene","chr","start","end","printed_sum","ratio_ko")],
    unrounded_sum=unrounded$re_mc_ko[j]+unrounded$re_hmc_ko[j],
    original_rule=unrounded$re_ratio_ko[j],without_floor=unrounded$unfloored_ko[j])
print(boundary,digits=12)
stopifnot(all(boundary$unrounded_sum<floor_signal),all(boundary$original_rule==0))

# 3. A positive signal and a zeroed share are compatible. Removing
# the threshold from printed inputs is a sensitivity check. The two
# experiments still have different biological and coverage profiles.
summary <- data.frame(shared=nrow(joined),apparent_losses=nrow(selected),
    positive_signal=sum(selected$positive_H),printed_zero=sum(!selected$positive_H),
    percent_positive=100*mean(selected$positive_H),below_in_print=sum(selected$positive_H & selected$below_in_print),
    historical_median=median(joined$delta_ratio_tet),
    no_floor_median=median(joined$raw_difference,na.rm=TRUE),
    no_floor_finite=sum(is.finite(joined$raw_difference)))
print(summary)
write_precise(summary,file.path(out,"tko_counts.tsv"))
write_precise(selected,file.path(out,"tko_losses.tsv.gz"))
write_precise(boundary,file.path(out,"tko_boundary.tsv"))
cat("Saved the apparent complete losses and boundary check in",out,"\n")
