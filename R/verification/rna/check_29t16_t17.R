# Rscript verification/rna/check_29t16_t17.R
# Each of 20,160 ridge fits in 29t16 uses standardized training data,
# a full-rank penalized Cholesky system and an intercept. Accumulated
# squared errors use 1e-8 + 1e-10 relative. Predictions, gains,
# chromosome intervals and regional weights use 1e-10 + 1e-10 relative.
# Require exact improved-chromosome counts, assignments and signs.
source("verification/rna/takei_checks.R")
source("29_takei/granule_comparisons.R")
checks <- samples <- list()
for (mode in c("median","fraction")) {
  branch <- paste0("ridge_",mode)
  specification <- paste0("takei_",mode,"_specifications.tsv")
  checks[[specification]] <- compare_sheet(read_panel_check(file.path(transfer,specification)),
     read_panel_check(file.path(takei_replay,branch,"specifications.tsv")),specification)
  simulated <- as.matrix(fread(file.path(transfer,paste0("takei_",mode,"_prediction_draws.tsv.gz"))))
  samples[[mode]] <- check_multinomial(simulated,branch,51247L)
  trace <- fread(file.path(takei_replay,branch,"draws.tsv"))
  stopifnot(nrow(trace)==12L,all(trace$sha==samples[[mode]]$digest))
  for (suffix in c("models","errors","fitted")) {
    name <- paste0(mode,"_",suffix,".tsv.gz")
    checks[[name]] <- takei_table(name,atol=if (suffix=="errors") 1e-8 else 1e-10,rtol=1e-10,
       signed=c("delta","low","high","held_delta","q2","baseline","pred_me3_d","pred_early_me3_d",
                "pred_k36me2_d","pred_rna_d","pred_age_interaction","pred_focal_d"))
  }
}
for (name in c("coverage.tsv","agreement.tsv","weights.tsv.gz","k36.tsv","k36_differences.tsv",
               "prediction.tsv","errors.tsv.gz")) {
  label <- paste0("granule_",name)
  checks[[label]] <- takei_table(label,atol=if (name=="errors.tsv.gz") 1e-8 else 1e-10,
       rtol=1e-10,signed=c("spearman","pearson","delta","chr_low","chr_high",
                            "cluster_1_minus_0","low","high","baseline"))
}
samples$regional <- check_multinomial(as.matrix(fread(file.path(transfer,"granule_prediction_draws.tsv.gz"))),
                                     "granule",36714L)
samples$weights <- check_multinomial(chromosome_draws(prediction_chromosomes),"granule",878839L)
draws <- rbindlist(samples)
write_precise(draws,"verification/rna/29t16_draws.tsv")
stopifnot(!any(draws$changed>0))
write_checks(do.call(rbind,unname(checks)),"verification/rna/29t16_t17.tsv")
