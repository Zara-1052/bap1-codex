# 67_snp_blocks/section_67i_genotype_scan.R
# Which dosage differences survive searching all measurable megabases?
# Unit    One putative animal per genomic window, with whole-animal label permutations.
# Inputs  67h dosage, animal labels and assignments. 67h2 supplies the earlier support sensitivity.
# Outputs 67_snp_blocks/tables/window_genotype_tests.tsv.gz, permutation_min_p.tsv and cohort_dose_differences.tsv.gz.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67i_genotype_scan.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/carrier_tests.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
animals <- read.delim(file.path(out,"animals.tsv"))
library_values <- readRDS(file.path(out,"library_windows.rds"))
consensus <- readRDS(file.path(out,"choices.rds"))
data.table::setDTthreads(1L)
seed <- 20261219L
n_draws <- 1000L

# 1. Exclude developmental wild types and any conflicting animal sets.
# A window with fewer than six measured animals, or fewer than two
# measured members of either group, cannot enter the original family.
labeled <- subset(animals,genotype %in% c("ctrl","mut"))
dose <- consensus$dose[,labeled$animal,drop=FALSE]
mutant <- labeled$genotype=="mut"
support <- !is.na(dose)
keep <- rowSums(support)>=6L & rowSums(support[,mutant])>=2L & rowSums(support[,!mutant])>=2L
keys <- library_values$keys
decisions <- data.frame(keys,observed=rowSums(support),n_ctrl=rowSums(support[,!mutant]),
                        n_mut=rowSums(support[,mutant]),included=keep)
write_precise(decisions,file.path(out,"scan_support.tsv"))
cat(sum(keep),"tested of",length(keep),"measurable windows\n")
x <- dose[keep,,drop=FALSE]
example <- x["chr8:57",]
print(table(carrier=example>0,genotype=labeled$genotype,useNA="ifany"))

# 2. Apply the original empirical family correction to the carrier
# test only. The independent verifier later uses a different support
# threshold and a separate permutation family.
draws <- label_draws(labeled$genotype,n_draws,seed)
colnames(draws) <- labeled$animal
fit <- test_carriers(x>0,mutant,draws,minimum=2L)
carrier <- fit$observed
print(quantile(fit$min_p,c(.01,.05,.5)))
saveRDS(draws,file.path(out,"permutation_labels.rds"))
saveRDS(fit$table_codes,file.path(out,"permutation_tables.rds"))
write_precise(data.frame(perm_min_p_carrier=fit$min_p),file.path(out,"permutation_min_p.tsv"))

# 3. Report the secondary homozygote test and rank-sum test too.
# Dosages have at most three values and therefore ties. Use the
# tie-corrected asymptotic rank test with continuity correction.
counts <- data.frame(mut_hom=rowSums(x[,mutant]==2,na.rm=TRUE),
                     ctrl_hom=rowSums(x[,!mutant]==2,na.rm=TRUE),
                     mean_dose_mut=rowMeans(x[,mutant],na.rm=TRUE),
                     mean_dose_ctrl=rowMeans(x[,!mutant],na.rm=TRUE))
hom_code <- carrier_code(counts$mut_hom,carrier$n_mut,counts$ctrl_hom,carrier$n_ctrl)
hom_test <- carrier_probabilities(hom_code)
hom <- hom_test$historical[match(hom_code,hom_test$code)]
rank_test <- apply(x,1,function(v) {
  keep <- !is.na(v)
  if (length(unique(v[keep]))<2L) return(1)
  wilcox.test(v[mutant & keep],v[!mutant & keep],exact=FALSE,correct=TRUE)$p.value
})
tests <- data.frame(keys[keep,],carrier[1:4],counts,p_carrier=carrier$p_carrier,p_hom=hom,
                    p_mannwhitney=rank_test,p_carrier_fwer_perm=carrier$p_carrier_fwer_perm,
                    row.names=NULL)
print(with(tests,table(chrom,p_carrier_fwer_perm<.05)))
print(head(tests[order(tests$p_carrier),]))
saveRDS(tests,file.path(out,"tests.rds"))
write_precise(tests,file.path(out,"window_genotype_tests.tsv.gz"),digits=4L)

# 4. Treat mathematically equal Fisher probabilities as ties. The
# original tail summation can put identical fractions on opposite
# sides of a minimum-P comparison. Report the separate integer-count
# version, preserving the original reported family and membership.
tie_check <- data.frame(tests[c("chrom","mb","p_carrier","p_carrier_fwer_perm")],
                        exact_p=fit$exact_p,exact_adjusted=fit$adjusted_exact)
tie_check$changed <- tie_check$p_carrier_fwer_perm!=tie_check$exact_adjusted
tie_check$crossed <- (tie_check$p_carrier_fwer_perm<.05)!=(tie_check$exact_adjusted<.05)
print(table(tie_check$changed,tie_check$crossed))
write_precise(tie_check,file.path(out,"probability_ties.tsv.gz"))
write_precise(fit$probabilities,file.path(out,"carrier_tables.tsv.gz"))

# 5. Library-level imbalances are about each individual assay.
# Independent labels were permuted at animal level above, and never
# between assay-specific libraries in the tests reported below.
by_assay <- list()
for (assay in sort(unique(libraries$assay),method="radix")) {
  ids <- libraries$assay==assay
  cases <- libraries$lib[ids & libraries$genotype=="mut"]
  controls <- libraries$lib[ids & libraries$genotype=="ctrl"]
  if (!length(cases) || !length(controls)) next
  a <- library_values$dose[,cases,drop=FALSE]
  b <- library_values$dose[,controls,drop=FALSE]
  rows <- data.frame(assay,keys,n_mut=rowSums(!is.na(a)),n_ctrl=rowSums(!is.na(b)),
    mut_carriers=rowSums(a>0,na.rm=TRUE),ctrl_carriers=rowSums(b>0,na.rm=TRUE),
    dose_diff=rowMeans(a,na.rm=TRUE)-rowMeans(b,na.rm=TRUE),row.names=NULL)
  by_assay[[assay]] <- subset(rows,n_mut>0 & n_ctrl>0)
}
cohorts <- do.call(rbind,by_assay)
saveRDS(cohorts,file.path(out,"assay_differences.rds"))
write_precise(cohorts,file.path(out,"cohort_dose_differences.tsv.gz"),digits=3L)
cat("Saved",nrow(tests),"animal tests and",nrow(cohorts),"library contrasts in",out,"\n")
