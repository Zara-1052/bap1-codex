# 24_normalization/method_labels.R
# The report and figure answer different questions and select slightly
# different subsets. Keep their choices explicit before drawing panels.
display <- c(M2a_lab_tracks="Lab percentile, plotted",
             M2b_lab_rule_fragments="Lab percentile, fragments",
             M3_tmm_peaks="TMM, consensus peaks",
             M7_csif="ChIPseqSpikeInFree",
             M1_depth="Depth (library share)",
             M9b_invariant_heldout="Genotype-stable regions",
             M9a_invariant_heldout="Control-stable regions",
             M5_median_ratio_bins10k="Median ratio, 10 kb",
             M4a_tmm_bins10k="TMM, all 10 kb windows",
             M0_ecoli_carryover="E. coli carry-over",
             M6a_unmarked_far100="Quiet, over 100 kb away",
             M4b_tmm_bins10k_peakfree="TMM, peak-free 10 kb",
             M6b_unmarked_far100_noDB="Quiet, also away from DiffBind",
             M8_bound_IgG1_q0.01="IgG background, 1st percentile",
             M8_bound_territory_q0.01="Uniform background, 1st percentile",
             M8_bound_input_own_q0.01="Input background, 1st percentile")
adult_methods <- names(display)[1:15]
esc_methods <- names(display)[c(5,3,9,12,8,11,4,16,15,7,6)]
report_methods <- c(adult_methods[c(1:3,5:7,4,8:13)],"M8_bound_IgG1_q0.005",
                   "M8_bound_IgG1_q0.01","M8_bound_IgG1_q0.05",
                   "M8_bound_IgG2_q0.01","M8_bound_territory_q0.01")
classes_shown <- c(hox="Hox",ov_down="DiffBind\ndown",me3_only="H3K27me3\ndomains",
   quiet_genic="Quiet\ngenic",quiet_inter="Quiet\nintergenic",flank="Flank\n≤5 kb",
   ub_other="Other ub\npeaks",active="Active\nsites",ov_up="DiffBind\nup")
points_shown <- c(M2a_lab_tracks="Lab",M3_tmm_peaks="TMM peaks",M1_depth="Depth",
          M5_median_ratio_bins10k="Median ratio",M6a_unmarked_far100="Far quiet",
          M8_bound_IgG1_q0.01="IgG bound")

