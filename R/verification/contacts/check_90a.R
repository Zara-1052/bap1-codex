# Rscript verification/contacts/check_90a.R
source("verification/contacts/compare.R")
ref <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna/results/hic"
out <- "90_genotype/tables"
# The raw records, draw identity and coverage gates are discrete.
archived <- fread(file.path(ref,"hic_counts.tsv.gz"))
actual <- fread(file.path(out,"hic_counts.tsv.gz"))
archived[,complete:=all(core_bins_nonzero==3 & flank_bins_nonzero==20),by=.(stage,locus)]
archived[,eligible:=complete | locus=="Bap1"]
checks <- list(
    check_columns(actual,archived,"all 1 kb counts and eligibility",keys=c("stage","library","locus")),
    check_columns(fread(file.path(out,"hic_loci.tsv")),unique(archived[,.(locus)]),"ordered selected draws"),
    check_columns(fread(file.path(out,"hic_bap1_bins.tsv")),fread(file.path(ref,"hic_bap1_bins.tsv")),
                  "single-bin counts",keys=c("stage","library","bin_start")))
write_comparisons(checks,"90a.tsv")
