# Rscript verification/chromatin/check_21e.R from research/R.
# Newton gradient and decrement thresholds are 1e-9. Each comparison
# tests all support decisions and retained IDs exactly. Allow 2e-8 absolute
# on balance moments, 2e-10 on individual normalized weights and 5e-7 in
# percentage points (small float differences, weighted sums and quantiles).
# Permit 1e-8 relative on ESS, a reciprocal of squared small weights.
source("verification/chromatin/compare_tables.R")
out <- "21_variant/tables"
ref <- "../investigations/asymmetry/results"
source("verification/chromatin/arm_reference.R")
source("shared/formats.R")
for (historical in c(FALSE,TRUE)) {
  source_dir <- if (historical) file.path(ref,"number_splits") else ref
  destination <- if (historical) file.path(out,"historical") else out
  id <- if (historical) "number" else "run"
  fields <- c("reference","band","selector","chip_split","model","dna_test")
  x <- fread(file.path(destination,"balance_checks.tsv.gz"))
  compare_arms(paste0("21e_",id,"_features"), x, file.path(source_dir,"balance_checks.tsv.gz"),
                 c(fields,"feature"), c("unweighted","weighted","imbalance","threshold","intercept","ess_ratio"),
                 atol=2e-8,thresholds=list(imbalance=.005,intercept=.0001,ess_ratio=.02))
  effects <- fread(file.path(destination,"balanced.tsv"))
  measures <- setdiff(names(effects), c(fields,"N","supported","outcome"))
  compare_arms(paste0("21e_",id,"_effects"), effects, file.path(source_dir,"balanced.tsv"), c(fields,"outcome"),
                 measures, atol=5e-7,rtol=1e-8,thresholds=list(effect=0,chr025=0,chr975=0,ESS=500))
}
# The historical per-locus files were superseded. Compare every
# assignment to the independently regenerated run-based weights.
for (f in Sys.glob(file.path(out,"weights","*.rds"))) {
  label <- sub(".rds$","",basename(f))
  x <- readRDS(f)
  y <- read_parquet(file.path(replayed,"weights",paste0(label,".parquet")))
  compare_arms(paste0("21e_weights_",label), x,y,"id",setdiff(names(x), c("id","orientation")),2e-10)
}
# The support diagnostic preceded the run-based correction. The unpenalized
# separating model has no finite optimum. Record solver differences separately.
input <- grep("^[AB] (A|None) [09] ", readLines("../logs/asymmetry_support.log"), value = TRUE)
pieces <- do.call(rbind,strsplit(input," +"))
prior <- data.table(chip_split=pieces[,1],model=ifelse(pieces[,2]=="None","baseline",
                         ifelse(pieces[,3]=="9","other_marks","baseline_DNA")),penalty=as.numeric(pieces[,4]),
                    ESS=as.numeric(pieces[,6]),max_weight=as.numeric(pieces[,9]),errors=as.numeric(pieces[,12]),
                    intercept=as.numeric(pieces[,14]),residual=as.numeric(pieces[,16]),worst=pieces[,17])
observed <- fread(file.path(out,"historical/overlap_diagnostic.tsv"))
paired <- merge(observed,prior,by=c("chip_split","model","penalty"),suffixes=c("_R","_prior"))
stopifnot(nrow(paired) == 18L)
paired[, delta_ess := ESS_R - ESS_prior]
paired[, delta_residual := residual_R - residual_prior]
paired[, supported_prior := ESS_prior >= 500 & ESS_prior >= .02*32726 &
                            abs(intercept_prior) < .0001 & residual_prior < .005]
fwrite(paired,file.path(arm_proof,"21e_separation.tsv"),sep="\t")
stopifnot(all(paired$supported == paired$supported_prior))
print(paired[abs(delta_ess) > 1e-4 | worst_R != worst_prior])
