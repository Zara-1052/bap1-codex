# From research/R run   Rscript verification/rna/check_16r.R
source("verification/rna/check_table.R")
out <- "16_external_rna/stages/TRAP_KD/full_exon_equal_depth_"
ref <- "../investigations/perturbation_rna/results/full_exon_equal_depth_"
records <- compare_sheet(paste0(out,"count_digests.tsv"),"verification/rna/16r_reference.tsv","count_digests")
samples <- compare_sheet(paste0(out,"sample_assignments.tsv"),paste0(ref,"sample_assignments.tsv"),"sample_assignments")
summary <- compare_sheet(paste0(out,"sensitivity.tsv"),paste0(ref,"sensitivity.tsv"),"sensitivity",
    atol = 1e-9,rtol = 1e-9,signed = c("brd4_minus_etv1","etv1_minus_top"))
write_checks(rbind(records,samples,summary),"verification/rna/16r.tsv")
