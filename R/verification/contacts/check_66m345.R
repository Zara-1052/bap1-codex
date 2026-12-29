# Rscript verification/contacts/check_66m345.R
# Counts and eligibility exact. Nine-digit model exports allow 5.1e-9
# relative plus 1e-11 absolute for shape and summation order. Unrounded
# GST library means allow 1e-11. Recast the four decimal float32 fields
# to their original dtype, with zero-tolerance group comparisons.
source("verification/contacts/compare.R")
source("66_noncg/spatial_assays.R")
folder <- "66_noncg/tables"
old <- "../investigations/noncg/results"
common <- c("assay","group","subset")
keys <- list(CH_libraries = c("method","context","code"), CH_contrasts = c("method","context","design"),
    GST_libraries = "track",GST_contrasts = c("stage","batch"),GST_tests = c("stage","batch","quantity","relative_to_other"),
    GST_locus = c("batch","pseudocount"),density_scenarios = c("method","support","chemical","CAC_weight"))
checks <- list()
for (tag in names(keys)) {
    file <- paste0("spatial_",tag,".tsv")
    key <- c(common,keys[[tag]])
    a <- fread(file.path(folder,file),na.strings = c("NA",""))
    b <- fread(file.path(old,file),na.strings = c("NA",""))
    exact <- c("n","n_per_genotype","n_ctrl","n_mut","df","n_batch_perm","n_pair_perm","observed_both",
               grep("(_n$|_loci$)",names(b),value = TRUE))
    if (tag == "GST_libraries") {
        b[, (spatial_context_fields) := lapply(.SD,float32),.SDcols = spatial_context_fields]
        exact <- c(exact,spatial_context_fields)
    }
    checks[[file]] <- check_columns(a,b,file,key,tolerance = 1e-11,
                        relative = if (tag == "GST_libraries") 0 else 5.1e-9,exact = exact)
    both <- merge(a,b,by = key)
    for (field in intersect(c("ci95_low","ci95_high","diff_log2ratio","flank_minus_core","core_minus_flank",
                    "core_minus_flank_library","core","flank","inner"),names(b))) {
        stopifnot(identical(sign(both[[paste0(field,".x")]]),sign(both[[paste0(field,".y")]])))
    }
    if (tag == "GST_tests") {
        stopifnot(all(round(both$two_sided_batch_permutation.x * both$n_batch_perm.x) ==
                      round(both$two_sided_batch_permutation.y * both$n_batch_perm.y)),
                all(round(both$two_sided_pair_swap.x * both$n_pair_perm.x) ==
                      round(both$two_sided_pair_swap.y * both$n_pair_perm.y)))
    }
}
write_comparisons(checks,"66m345.tsv")
