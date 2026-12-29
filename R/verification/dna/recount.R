# Rscript verification/dna/recount.R
source("verification/core/compare.R")
data.table::setDTthreads(2)
new <- "07_regional_counts/tables"
historical <- "07_regional_counts/historical"
coords <- "../reviews/final/coordinates"
p12 <- "../investigations/assay_model/results"
adult <- "../investigations/counts/results"
checks <- list()
# Region counts, masks, signatures and all keys are exact. The pilot
# medians are differences of fractions after 12-digit serialization.
checks$schema <- compare_tables(file.path(new,"P12_chr19_schema.tsv"), file.path(p12,"P12_chr19_schema.tsv"),
  "possible_definitions", numeric_fields = c("median_error_mc","median_error_hmc"), atol = 2e-15)
checks$flow <- compare_tables(file.path(new,"flow.tsv"), file.path(coords,"flow.tsv"), "eligibility",
                             c("stage","unit","category","archived"))
for (f in c("omitted_adult_peaks.tsv","P12_duplicated_summit.tsv")) {
  checks[[f]] <- compare_tables(file.path(new,f), file.path(coords,f), f, c("Peak_Chr","Peak_Start","Peak_End"),
      c("Fold","FDR","Conc","Conc_mut","Conc_ctrl","p.value"), rtol = 6e-13, atol = 1e-16)
}
for (age in c("P12","adult")) {
  src <- if (age == "adult") adult else p12
  sample_name <- paste0(age, "_samples.tsv")
  checks[[sample_name]] <- compare_tables(file.path(new, sample_name), file.path(src, sample_name), sample_name)
  for (unit in c("genes","peaks")) {
    label <- paste(age, unit, sep = "_")
    name <- paste0(label, if (age == "P12") "_counts.tsv.gz" else "_records.tsv.gz")
    current <- read_tsv(file.path(historical, name))
    previous <- read_tsv(file.path(src, name))
    # Compare unrounded p and q at relative precision only. Direct group
    # differences can differ in the last double digit under alternate sums.
    decimal <- grep("^(mc_|hmc_|new_.*delta|mean_coverage|new_depth)", names(previous), value = TRUE)
    prob <- intersect(decimal, c("mc_p","hmc_p","mc_q","hmc_q"))
    checks[[name]] <- compare_tables(current[setdiff(names(current),prob)], previous[setdiff(names(previous),prob)],
      name, numeric_fields = setdiff(decimal,prob), atol = 3e-15, rtol = 6e-12)
    checks[[paste0(name,"_pq")]] <- compare_tables(current[prob], previous[prob], paste0(label,"_probabilities"),
                                                    numeric_fields = prob, rtol = 6e-12)
    if (age == "adult") {
      early_pilot <- read_tsv(file.path(src, paste0("pilot_", unit, "_records.tsv.gz")))
      checks[[paste0(label,"_chr1")]] <- compare_tables(current[current$chrom == "chr1", ], early_pilot,
          paste0(label,"_pilot"), numeric_fields = decimal, atol = 3e-15, rtol = 6e-12)
    }
    restored <- readRDS(file.path(new, paste0(label, ".rds")))
    checks[[label]] <- compare_tables(restored, file.path(coords, paste0(label, ".tsv.gz")), label)
    annotated <- paste0(label, "_regions.tsv.gz")
    checks[[annotated]] <- compare_tables(file.path("07_regional_counts/bed", annotated),
                                          file.path(coords, annotated), annotated)
  }
}
agreement <- read_tsv(file.path(new, "P12_agreement.tsv"))
prior <- read_tsv(file.path(p12, "P12_agreement.tsv"))
stopifnot(all(file.exists(agreement$path)))
# File format changed from NPZ to RDS. All values compared in core/counts.R.
checks$early <- compare_tables(subset(agreement, select = -path), subset(prior, select = -path),
                               "early", c("chrom","panel"))
qc <- read_tsv(file.path(new, "adult_release_check.tsv"))
for (source in c("adult","pilot")) {
  old <- read_tsv(file.path(adult, paste0(source, "_release_check.tsv")))
  checks[[paste0(source,"_audit")]] <- compare_tables(qc[qc$chrom %in% old$chrom, ], old,
    paste0(source, "_release"), c("chrom","unit"), grep("_pp$", names(qc), value = TRUE),
    atol = 5e-14, rtol = 6e-12)
}
direct <- read_tsv(file.path(new, "direct_checks.tsv"))
stopifnot(nrow(direct) == 760, all(direct$max_abs == 0))
save_comparison(do.call(rbind, checks), "verification/dna/recount.tsv")
