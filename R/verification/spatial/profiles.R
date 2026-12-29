# Rscript verification/spatial/profiles.R
source("verification/core/compare.R")
source("shared/formats.R")
new <- "40_spatial/tables"
ref <- "../investigations/spatial/results"
root <- file.path(Sys.getenv("BAP1_RETAINED","/data2/codex/work/retained"),"spatial")
# Exact integer site sums and counts. Per-locus pilot rates and fractional
# contributions may differ by rounding in up to 1000 additions, so use
# 1e-10 absolute and report every numerical mismatch. Retain array order.
fields <- list()
for (file in c("atac_exact","wgbs")) {
  r <- readRDS(file.path("40_spatial/panels",paste0(file,".rds")))
  o <- read_npz(file.path(root,paste0(file,".npz")))
  stopifnot(setequal(names(r),names(o)))
  for (key in names(r)) {
    x <- r[[key]]
    y <- o[[key]]
    stopifnot(length(x) == length(y), identical(dim(x),dim(y)), all(is.finite(x)), all(is.finite(y)))
    error <- abs(x - y)
    tolerance <- if (file == "atac_exact" || key == "rows") 0 else 1e-10
    fields[[paste(file,key)]] <- data.frame(file,key,entries=length(x),max_abs=max(error),tolerance,
                                           changed=sum(error!=0),failed=sum(error>tolerance))
  }
}
arrays <- do.call(rbind, fields)
print(arrays)
data.table::fwrite(arrays, "verification/spatial/arrays.tsv", sep="\t")
stopifnot(all(arrays$failed == 0))

# 9 significant digits in profile files. Other outputs use unrounded
# inputs except composition, which reads those rounded profiles. Require
# exact indices, thresholds, support sizes and indicator counts.
checks <- list()
for (file in c("atac_profiles.tsv.gz","atac_profile_sums_by_chrom.tsv.gz","profile_composition.tsv",
               "genome_uncertainty.tsv","locus_signs.tsv","adult_sign_flips.tsv","by_chromosome.tsv",
               "batch_concordance.tsv","composition.tsv","control_endpoints.tsv",
               "wgbs_library.tsv","wgbs_pair.tsv","wgbs_all_four.tsv","wgbs_delta.tsv")) {
  x <- read_tsv(file.path(new,file))
  y <- read_tsv(file.path(ref,file))
  keys <- intersect(c("group","subset","unit","region","zone","mark","threshold","chrom","component",
                      "permutation","ctrl","mut","sample","ref","effect","distance"),names(y))
  exact <- c(keys,"n","n_in_chr","nsites","npeaks","n_peaks","n_shared_cpg","n_peaks_hit",
             "n_observed","modified","observed","genotype")
  continuous <- if (file == "locus_signs.tsv") character() else setdiff(names(y), exact)
  summaries <- startsWith(file, "atac_profile")
  checks[[file]] <- compare_tables(x,y,file,keys,continuous,
          atol = if (summaries) 1e-8 else 2e-9, rtol = if (summaries) 6e-9 else 2e-11)
}
save_comparison(do.call(rbind,checks), "verification/spatial/profiles.tsv")
