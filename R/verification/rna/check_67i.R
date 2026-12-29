# From research/R after replay_67_animals.py   Rscript verification/rna/check_67i.R
source("verification/rna/snp_checks.R")
source("shared/formats.R")
checks <- differences <- list()
for (variant in c("shared","all_union")) {
  src <- file.path("verification/rna/iterations/67_animals",variant)
  now <- if (variant=="shared") current67 else "67_snp_blocks/earlier/all_union"
  observed <- readRDS(file.path(now,"tests.rds"))
  previous <- read67("window_genotype_tests.tsv.gz",src)
  if (variant=="shared") {
    checks$release <- release67("window_genotype_tests.tsv.gz",observed)
    checks$assay <- release67("cohort_dose_differences.tsv.gz",readRDS(file.path(now,"assay_differences.rds")),digits=3L)
  }
  checks[[variant]] <- compare_sheet(observed,previous,paste(variant,"tests"),atol=1e-10,rtol=1e-10,
    hits=c("p_carrier","p_hom","p_mannwhitney","p_carrier_fwer_perm"),exact="p_carrier_fwer_perm")
  checks[[paste0(variant,"cohort")]] <- compare_sheet(readRDS(file.path(now,"assay_differences.rds")),
             read67("cohort_dose_differences.tsv.gz",src),paste(variant,"library contrasts"),signed="dose_diff")
  minima <- read67("permutation_min_p.tsv",now)
  checks[[paste(variant,"minimum")]] <- compare_sheet(minima,read67("permutation_min_p.tsv",src),
                       paste(variant,"minima"),atol=1e-10,rtol=1e-10)
  original_labels <- read_npy(file.path(src,"labels.npy"))
  draws <- readRDS(file.path(now,"permutation_labels.rds"))
  stopifnot(identical(dim(original_labels),dim(draws)),all(original_labels==draws))
  # Check all label applications and tie-corrected FWER independently
  # via one permutation at a time and integer count tables.
  consensus <- readRDS(file.path(now,"choices.rds"))
  support <- read67("scan_support.tsv",now)
  x <- consensus$dose[support$included,colnames(draws)]>0
  codes <- readRDS(file.path(now,"permutation_tables.rds"))
  errors <- vapply(seq_len(nrow(draws)),function(i) {
    a <- x[,draws[i,],drop=FALSE]
    b <- x[,!draws[i,],drop=FALSE]
    n <- rowSums(!is.na(a))
    m <- rowSums(!is.na(b))
    code <- rowSums(a,na.rm=TRUE)+64*n+4096*rowSums(b,na.rm=TRUE)+262144*m
    code[n<2 | m<2] <- NA_real_
    original <- codes[,i+1L]
    sum(xor(is.na(code),is.na(original)))+sum(code!=original,na.rm=TRUE)
  },0)
  stopifnot(!any(errors!=0))
  before <- readRDS(file.path("verification/rna/iterations/67i_initial",variant,"tests.rds"))
  tie <- read67("probability_ties.tsv.gz",now)
  differences[[variant]] <- data.frame(variant,rows=nrow(observed),draws=nrow(draws),
       allocations=length(draws),tables=nrow(x)*nrow(draws),changed_cells=sum(errors),
       initial_adjusted=sum(before$p_carrier_fwer_perm!=previous$p_carrier_fwer_perm),
       historical_adjusted=sum(observed$p_carrier_fwer_perm!=previous$p_carrier_fwer_perm),
       exact_tie_changes=sum(tie$changed),exact_tie_crossings=sum(tie$crossed),
       discoveries=sum(observed$p_carrier_fwer_perm<.05),
       min_p_cutoff=quantile(minima[[1]],.05,names=FALSE))
}
d <- do.call(rbind,differences)
print(d)
write_precise(d,"verification/rna/67i_decisions.tsv")
write_checks(do.call(rbind,checks),"verification/rna/67i.tsv")
