# Rscript verification/external/check_53v.R
source("verification/external/sequence_moments.R")
compare_moments("published","53v")
ev <- compare_tables("53_sequence/tables/purkinje_sources.tsv",
        "../investigations/sequence/results/purkinje_sources.tsv","counts",c("chrom","run"))
save_comparison(ev,"verification/external/53v_pc.tsv")
