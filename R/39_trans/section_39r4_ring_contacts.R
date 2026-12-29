# 39_trans/section_39r4_ring_contacts.R
# Is the direction of a RING1B contact change related to who selected it?
# Unit  one 100 kb anchor pair with a control RING1B peak at each end
# Inputs  39q4 earlier and current selections, 39r1 peak assignments,
#         39r2 single-pixel full-depth adult counts
# Outputs  39_trans/tables/{ring_pairs.tsv.gz,ring_selection.tsv,ring_split.tsv,
#          ring_changes.tsv,ring_coverage.tsv}
# Working directory  research/R. Rscript 39_trans/section_39r4_ring_contacts.R

source("39_trans/maps.R")
unions <- fread(file.path(out,"unions.tsv.gz"))
measurements <- fread(file.path(out,"observations.tsv.gz"))
sites <- fread(file.path(out,"anchor_states.tsv.gz"))
key <- c("bin1","bin2")
policies <- unique(unions$policy)

# 39r4.1  Use a single pixel and a separate inclusion rule ----------------
# Figure 7H requires a control RING1B peak in each midpoint ±50 kb
# window. It uses neither the 7C artifact mask nor the surrounding eight
# pixels. Preserve the full union before requiring finite measurements.
unions[, in_ring := sites$ring_control[bin1+1L] & sites$ring_control[bin2+1L]]
ctrl <- measurements[id=="adult_ctrl"]
mut <- measurements[id=="adult_mut"]
unions[, `:=`(oe_wt=ctrl[unions,on=key,oe],oe_ko=mut[unions,on=key,oe],
             count_wt=ctrl[unions,on=key,count],count_ko=mut[unions,on=key,count])]
unions[, valid := is.finite(oe_wt) & is.finite(oe_ko)]
coverage <- unions[,.(pairs=.N,ring=sum(in_ring),finite=sum(in_ring & valid)),by=.(age,policy)]
print(coverage)
write_precise(coverage,file.path(out,"ring_coverage.tsv"))

# 39r4.2  Floor zero cells before taking the ratio, then clip for display -
# Contrasts selected at P13 still measure adult mutants versus controls.
# Separating the two calculations keeps both the count and display rule
# inspectable for unusually strong contacts.
d <- unions[in_ring==TRUE]
d[, ratio := log2(pmax(oe_ko,.001)/pmax(oe_wt,.001))]
d[, log2 := pmin(2,pmax(-2,ratio))]
print(d[policy=="installed" & age=="adult"][1:3,
             .(chr1,mid1,chr2,mid2,count_wt,count_ko,oe_wt,oe_ko,ratio,log2)])
write_precise(d,file.path(out,"ring_pairs.tsv.gz"))

# 39r4.3  Test different origins and count the pairs in both groups once --
# A pair called in control need not be exclusive to control. Compute
# the overlap explicitly before calculating fractions and medians.
summarize_calls <- function(x) {
    valid <- x[valid==TRUE]
    data.table(n_ring_pairs=nrow(x),n_finite=nrow(valid),lost=sum(valid$log2<0),
         gained=sum(valid$log2>0),zero=sum(valid$log2==0),median_log2=median(valid$log2),
         median_unclipped=median(valid$ratio),fraction_weaker=mean(valid$ratio<0),
         log2_ratio_sums=log2(sum(valid$oe_ko)/sum(valid$oe_wt)),median_count=median(valid$contactCount))
}
summaries <- splits <- list()
for (rule in policies) {
    adult <- d[age=="adult" & policy==rule]
    earlier <- d[age=="P13" & policy==rule]
    groups <- list(adult_union=adult,adult_ctrl_only_calls=adult[in_ctrl==TRUE],
                adult_mut_only_calls=adult[in_mut==TRUE],selected_at_P13=earlier)
    summaries[[rule]] <- rbindlist(lapply(groups,summarize_calls),idcol="source")
    levels <- list(all=adult,control=groups$adult_ctrl_only_calls,mutant=groups$adult_mut_only_calls,
              control_only=adult[origin=="control_only"],mutant_only=adult[origin=="mutant_only"],
              both=adult[origin=="both"])
    splits[[rule]] <- rbindlist(lapply(levels,summarize_calls),idcol="selection")
}
summary <- rbindlist(summaries,idcol="policy")
summary[, set := paste(policy,source,sep="_")]
split <- rbindlist(splits,idcol="policy")
print(split[policy=="installed",.(selection,n_finite,lost,gained,fraction_weaker,median_unclipped)])
print(summary[source=="adult_union",.(policy,n_finite,lost,gained,fraction_weaker,median_log2)])
write_precise(summary,file.path(out,"ring_selection.tsv"))
write_precise(split,file.path(out,"ring_split.tsv"))
changes <- d[age=="adult" & valid==TRUE]
wide <- dcast(changes,chr1+mid1+chr2+mid2+log2~policy,value.var="origin")
write_precise(wide,file.path(out,"ring_changes.tsv"))
cat("Saved all RING1B changes by ascertainment group in",out,"\n")
