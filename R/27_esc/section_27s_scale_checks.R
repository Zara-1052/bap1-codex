# 27_esc/section_27s_scale_checks.R
# Could the input term or rounding a footprint to bins account for the
# observed ESC changes?
# Unit: one sample-specific scale or one WT/KO library pairing.
# Inputs: 27i calibrated mouse/fly counts, 27p exact midpoint assignments,
# 27q contrasts and 27r class ratios using non-vector WT peak definitions.
# Outputs: tables/composition/checks/ calibration terms, reconstructed
# H3K27me3 estimates, exact counts and shifts from the binned method.
# Working directory: research/R
# Rscript 27_esc/section_27s_scale_checks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
source("27_esc/esc_panels.R")
root <- "27_esc/tables"
folder <- file.path(root,"composition")
out <- file.path(folder,"checks")
dir.create(out,showWarnings=FALSE)
scale <- spike_factors(readRDS(file.path(root,"calibration/ev_metadata.rds")))
# Restore the original software's decimal round trip for the tiny
# residual differences between two expressions for the same scale.
received <- as.data.table(reparse_decimal(scale))
paired <- fread(file.path(folder,"nonvector/pair_effects.tsv"))[mode=="all" & mask=="esc"]
changes <- fread(file.path(folder,"nonvector/contrasts.tsv"))[mode=="all" & mask=="esc"]

# 27s.1  Rebuild each factor from four integer counts ----
# Verify input choice both by genotype and by its explicit GSM. Products
# of two large counts must be computed in double precision.
input <- received[mark=="input"]
expected <- input[match(received$cell,cell)]
by_id <- input[match(received$input_gsm,gsm)]
stopifnot(all(expected$gsm==received$input_gsm),identical(expected,by_id))
rebuilt <- 1e6*expected$fly_only/(as.numeric(received$fly_only)*expected$mouse_only)
audit <- received[,.(gsm,cell,mark,rep,input_gsm,expected_input=expected$gsm,
        control_ratio,control_ratio_recomputed=expected$mouse_only/expected$fly_only,
        rx_factor,rx_factor_recomputed=rebuilt,rel_diff=abs(rebuilt/rx_factor-1))]
recomputed <- audit[,.(gsm,cell,mark,rep,rx_factor,rx_rebuilt=rx_factor_recomputed,
                        rx_abs_diff=abs(rx_factor-rx_factor_recomputed))]
stopifnot(max(audit$rel_diff)<1e-9)
write_precise(audit,file.path(out,"chiprx_factor_check.tsv"))
write_precise(recomputed,file.path(out,"v4_esc_rx_rebuilt.tsv"))

# 27s.2  The same input term shifts all mark responses ----
# Reversing the choice of whether to include this factor changes the
# absolute interpretation of the second H3K27me3 domain estimate.
received[,rx_rebuilt:=rebuilt]
control <- received[mark!="input" & cell=="vec_wt"]
ko <- received[mark!="input" & cell=="vec_ko"]
pairs <- merge(control,ko,by=c("mark","rep"),suffixes=c("_wt","_ko"))
iw <- input[match(pairs$input_gsm_wt,gsm)]
ik <- input[match(pairs$input_gsm_ko,gsm)]
terms <- pairs[,.(mark,rep,wt=gsm_wt,ko=gsm_ko,
   log2_rx_ratio=log2(rx_rebuilt_ko/rx_rebuilt_wt),ip_fly_term=log2(fly_only_wt/fly_only_ko),
   input_term=log2((ik$fly_only/ik$mouse_only)/(iw$fly_only/iw$mouse_only)),
   fly_per_mouse_ip_wt=fly_only_wt/mouse_only_wt,fly_per_mouse_ip_ko=fly_only_ko/mouse_only_ko)]
effect <- paired[group %in% c("me3_only","quiet","active","readable")]
stopifnot(max(abs(effect$log2_rx-effect$log2_fly-terms$input_term[1L]))<1e-12)
wide <- dcast(effect,mark+group~pair,value.var=c("log2_fly","log2_rx","log2_share"))
domains <- paired[group=="me3_only" & mark=="tri"][order(pair)]
w <- terms[mark=="tri"][order(rep)]
stopifnot(identical(w$wt,domains$wt),identical(w$ko,domains$ko))
absolute <- domains[,.(pair,log2_share=log2(share_ko/share_wt),
       depth_term=log2((n_ko/share_ko)/(n_wt/share_wt)),
       reported_log2_rx=log2_rx,reported_log2_fly=log2_fly)]
absolute[,rx_with_input:=log2_share+depth_term+w$log2_rx_ratio]
absolute[,ip_fly_only:=log2_share+depth_term+w$ip_fly_term]
print(absolute)
write_precise(wide,file.path(out,"chiprx_input_term_effects.tsv"))
write_precise(terms,file.path(out,"v4_esc_rx_terms.tsv"))
write_precise(absolute,file.path(out,"v4_esc_me3_domains.tsv"))

# 27s.3  Replace every bin hit by an exact, unmasked base hit ----
# This changes two assumptions together. It checks how much room the
# combined choices leave for a boundary explanation.
raw <- fread(file.path(folder,"base_membership.tsv"))[mark %in% c("tri","ub")]
per_pair <- raw[,.(me3_only_minus_quiet=log2(me3_only[genotype=="KO"]/quiet[genotype=="KO"])-
                                           log2(me3_only[genotype=="WT"]/quiet[genotype=="WT"]),
                 active_minus_quiet=log2(active[genotype=="KO"]/quiet[genotype=="KO"])-
                                           log2(active[genotype=="WT"]/quiet[genotype=="WT"])),by=.(mark,rep)]
for (group in c("me3_only","active")) {
  old <- changes[contrast==paste0(group,"-quiet"),.(mark,rep=pair,estimate)]
  name <- paste0("orig_",group,"_minus_quiet")
  per_pair[old,on=c("mark","rep"),(name):=i.estimate]
}
print(per_pair)
write_precise(raw,file.path(out,"esc_recount_counts.tsv"))
write_precise(per_pair,file.path(out,"esc_recount_contrasts.tsv"))
cat("Saved base-resolution and calibration checks in",out,"\n")
