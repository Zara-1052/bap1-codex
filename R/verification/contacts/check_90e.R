# Rscript verification/contacts/check_90e.R
source("verification/contacts/compare.R")
out <- "90_genotype/tables"
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
a <- fread(file.path(out,"pilot_counts.tsv.gz"))
b <- fread(file.path(study,"results/em_wgbs/pilot_counts.tsv.gz"))
keys <- c("library","locus")
# Only estimated depth involves floating arithmetic. Allow 1e-11 counts
# for log evaluation and decimal conversion with denominators under 20 kb.
checks <- list(check_columns(a[assay=="pilot_WGBS_CG"],b[assay=="pilot_WGBS_CG"],"WGBS strand counts",keys),
               check_columns(a[assay=="pilot_EM_CH_sites"],b[assay=="pilot_EM_CH_sites"],"CH site occupancy",
                         keys,tolerance=1e-11,exact=c("core_obs","flank_obs","core_elig","flank_elig")))
write_comparisons(checks,"90e.tsv")
