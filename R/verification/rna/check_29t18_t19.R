# Rscript verification/rna/check_29t18_t19.R
# Check every eligible summit, decile membership, QR input and response
# on the two defined image populations. All binary and sign tests exact.
# Weighted fits use 1e-9 absolute + 1e-10 relative as in 29t14b–d.
source("verification/rna/takei_checks.R")
source("29_takei/conditional_profiles.R")
d <- image_sites("median","single")
counts <- site_counts(d)
d[,control_A:=rowMeans(counts[,9:10])]
d[,control_B:=rowMeans(counts[,11:12])]
checks <- designs <- samples <- list()
for (population in names(population_names)) {
  prefix <- population_names[[population]]
  branch <- paste0("conditional_",population)
  for (part in c("effects.tsv","rates.tsv","libraries.tsv.gz","weights.tsv.gz","support.tsv","unsupported.tsv")) {
    file <- paste(prefix,part,sep="_")
    checks[[file]] <- takei_table(file,atol=1e-9,rtol=1e-10)
  }
  profiles <- normal_profiles(d,population)
  i <- 0L
  for (r in 1:2) for (marker in unname(spatial_choices)) {
    groups <- stratified_quarters(profiles[[r]],marker)
    use <- which(groups$keep)
    for (rule in conditional_rules) {
      i <- i+1L
      matrix <- conditional_design(d[use],profiles[[r]][use],groups$stratum[use],marker,rule)
      designs[[length(designs)+1L]] <- check_site_design(matrix,groups$upper[use],branch,i)
    }
  }
  samples[[branch]] <- check_multinomial(chromosome_draws(d$chrom),branch,878839L)
}
for (file in c("paircheck_effects.tsv","paircheck_influence.tsv","paircheck_samples.tsv.gz"))
  checks[[file]] <- takei_table(file,atol=1e-9,rtol=1e-10)
samples$paired <- check_multinomial(chromosome_draws(d$chrom),"paircheck",878839L)
matrices <- rbindlist(designs)
print(matrices[,.(fits=.N,outside=sum(outside),maximum=max(largest)),by=branch])
write_precise(matrices,"verification/rna/29t18_matrices.tsv")
write_precise(rbindlist(samples),"verification/rna/29t18_draws.tsv")
write_checks(do.call(rbind,unname(checks)),"verification/rna/29t18_t19.tsv")
stopifnot(all(matrices$outside==0L),all(rbindlist(samples)$changed==0L))
