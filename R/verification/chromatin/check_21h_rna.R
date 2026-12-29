# Rscript verification/chromatin/check_21h_rna.R from research/R.
# The first grid measurement used the registered RNA table. Repeat every
# affected broad covariate from the freshly reconstructed 34_regional rows.
# Require identical keys, counts, effective sizes and derived float32 values.
source("verification/chromatin/compare_tables.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/grid_windows.R")
directory <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
out <- "21_variant/tables"
fresh <- "34_regional/tables"
ref <- "../investigations/contacts/results"
for (file in c("rna_bin_counts.tsv.gz","rna_bin_libraries.tsv")) {
  key <- if (file=="rna_bin_counts.tsv.gz") c("chrom","start","end") else "sample"
  compare_tables(paste0("21h_",sub(".tsv.*","",file)),file.path(fresh,file),file.path(ref,file),key)
}
rna <- fread(file.path(fresh,"rna_bin_counts.tsv.gz"))
sizes <- fread(file.path(fresh,"rna_bin_libraries.tsv"))
pc <- fread("03_regions/tables/adult_pc1.tsv.gz")
records <- list()
for (chr in chromosomes_mm10) {
  original <- fread(file.path(out,"grid",paste0(chr,"_eligibility.tsv.gz")))
  n <- nrow(original[arm_kb==25L])*2L
  broad <- broad_inputs(chr,n,rna,sizes,pc)
  for (w in grid_widths[grid_widths>=25L]) {
    rows <- original[arm_kb==w]
    d <- readRDS(grid_file(directory,chr,w))
    stopifnot(all(d$start==rows$start[rows$eligible]))
    renewed <- broad_responses(broad,w,nrow(rows),rows$eligible)
    for (field in names(renewed)) {
      a <- single_precision(renewed[[field]])
      b <- d[[field]]
      changed <- which(xor(is.na(a),is.na(b))|a!=b)
      if (length(changed)) stop("Broad covariate disagreement ",chr," ",w," kb ",field)
      records[[paste(chr,w,field)]] <- data.table(chrom=chr,arm_kb=w,field,n=length(a),changed=length(changed))
    }
  }
  cat(chr,"all RNA and compartment covariates matched\n")
}
fwrite(rbindlist(records),"verification/chromatin/21h_regenerated_broad.tsv",sep="\t")
