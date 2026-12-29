# Rscript verification/contacts/check_34k1_predictions.R
# The original released scores, not per-bin predictions. Execute only
# the inspected read-only functions in fresh memory. Use saved input
# arrays from that run. No part of this replay writes to the archive.
# Centered matrix solves can differ at 1e-9. Membership, phenotype,
# design, multiplicities and chromosome draws must agree exactly.
source("verification/contacts/axis_comparison.R")
source("34_regional/axis_models.R")
code <- "../investigations/contacts/code"
axes <- readLines(file.path(code, "axes.py"))
prediction <- readLines(file.path(code, "prediction.py"))
isolated <- function(lines, from, to) {
    start <- which(startsWith(lines, from))
    end <- which(startsWith(lines, to))
    stopifnot(length(start) == 1L, length(end) == 1L, start < end)
    lines[start:(end - 1L)]
}
# Capture the original array of chromosome draws before it goes out of
# scope. Keep the source object, label order and random engine unchanged.
comparison <- isolated(prediction, "def compare(", "def vscore(")
i <- grep("w=rng.multinomial", comparison)
stopifnot(length(i) == 1L)
comparison <- append(comparison, "    globals()['draws'] = (c, w)", after = i)
copy <- c("import numpy as np, pandas as pd",
          "from sklearn.linear_model import Ridge", "from sklearn.preprocessing import StandardScaler",
          isolated(axes, "UK=", "def cohort("),
          isolated(axes, "def forecast_cv(", "def benchmark("), comparison,
          "ref = pd.read_parquet('/data2/codex/work/retained/contacts/axis25.parquet', use_threads=False)",
          "ref = ref[ref.ncg >= 10].reset_index(drop=True)",
          "pop = {'all':ref.ncg>=10, '100CG':ref.ncg>=100, 'marked_AB':ref.both&ref.flip,",
          "       'no_ub':ref.ub_bp==0, 'non_genic':ref.genes_bp==0, 'no_CGI':ref.islands_bp==0,",
          "       'no_open':ref.atac_bp==0, 'near':ref.near_n>=10, 'far':ref.far_n>=10, 'distal':ref.distal_n>=10}",
          "def estimate(cohort):",
          "    x=ref[pop[cohort]].reset_index(drop=True)",
          "    targets=['mc','hmc','total']",
          "    if cohort in ['near','far','distal']:",
          "        fields=[cohort+'_'+k for k in targets]",
          "    else:",
          "        targets.append('fraction')",
          "        fields=['adult_'+k+'_response' for k in targets]",
          "    y=x[fields].to_numpy(dtype=float)",
          "    forecasts=forecast_cv(x, SETS, y)",
          "    rows=[]",
          "    for j, target in enumerate(targets):",
          "        df=pd.DataFrame({'chrom':x.chrom,'y':y[:,j],**{k:v[:,j] for k,v in forecasts.items()}})",
          "        rows.append(compare(df,NEST)[1].assign(outcome=target))",
          "    return forecasts,pd.concat(rows,ignore_index=True),draws")
stopifnot(!any(grepl("to_csv|to_parquet|open[(]|subprocess|save[(]|tsv[(]", copy)))
cat("Read-only source SHA256\n")
for (name in c("axes.py", "prediction.py")) cat(name, digest::digest(file.path(code,name), file = TRUE, algo = "sha256"), "\n")
reticulate::py_run_string(paste(copy,collapse = "\n"))
old <- reticulate::import_main(convert = FALSE)
d <- regional_bins()
design <- readRDS(file.path(axis_tables,"axis25_predictions.rds"))
eligibility <- readRDS(file.path(axis_tables,"axis25_eligibility.rds"))
errors <- fread(file.path(axis_tables,"axis25_chromosomes.tsv"))
stopifnot(identical(names(design$predictors), names(reticulate::py_to_r(old$SETS))))
for (key in names(design$predictors)) stopifnot(identical(design$predictors[[key]], unlist(reticulate::py_to_r(old$SETS[[key]]))))
checks <- rank_records <- list()
for (cohort_name in names(eligibility$outcomes)) {
    x <- d[eligibility$eligible[[cohort_name]]]
    y <- as.matrix(x[, unname(eligibility$outcomes[[cohort_name]]), with = FALSE])
    estimates <- if (cohort_name == "all") design$predictions else
        chromosome_predictions(x, design$predictors, y, numerical_order = "release")
    native <- chromosome_predictions(x, design$predictors, y)
    source_fit <- old$estimate(cohort_name)
    columns <- as.data.table(reticulate::py_to_r(source_fit[[1L]]))
    key <- c("model1","model2","outcome","chrom")
    actual <- errors[cohort == cohort_name]
    for (v in list(actual, columns)) v[, direction := sign(sse_saved)]
    checks[[paste(cohort_name, "chromosomes")]] <- check_columns(actual, columns,
           paste(cohort_name, "summed errors"), key, tolerance = 1e-8, relative = 1e-10, exact = c("n","direction"))
    draws <- source_fit[[2L]]
    labels <- array_from_file(draws[[0L]])
    weights <- chromosome_draws(x$chrom)
    stopifnot(all(labels == colnames(weights)), all(array_from_file(draws[[1L]]) == weights))
    if (cohort_name == "all") stopifnot(identical(weights, design$weights))
    loci <- x[, .(chrom,start)]
    for (name in names(estimates)) {
        a <- estimates[[name]]
        b <- array_from_file(source_fit[[0L]][[name]])
        colnames(a) <- colnames(b) <- names(eligibility$outcomes[[cohort_name]])
        id <- paste(cohort_name, name)
        native_matrix <- native[[name]]
        for (j in seq_len(ncol(a))) {
            old_rank <- rank(b[, j])
            new_rank <- rank(a[, j])
            native_rank <- rank(native_matrix[, j])
            changed <- which(old_rank != native_rank | new_rank != old_rank)
            if (length(changed)) {
                rank_records[[paste(id,j)]] <- data.table(cohort = cohort_name, model = name,
                    outcome = colnames(a)[j], loci[changed], release = b[changed,j], matched = a[changed,j],
                    native = native_matrix[changed,j], original_rank = old_rank[changed],
                    matched_rank = new_rank[changed], native_rank = native_rank[changed])
            }
        }
        checks[[id]] <- check_columns(cbind(loci, as.data.table(a)), cbind(loci, as.data.table(b)),
                       id, c("chrom","start"), tolerance = 1e-9)
    }
    cat(cohort_name, "checked", nrow(y) * ncol(y) * length(estimates), "predictions,",
        length(weights), "draw counts\n")
}
changed <- rbindlist(rank_records)
write_precise(changed, "verification/contacts/34k1_changed_ranks.tsv.gz")
print(changed[, .(n = .N, max_difference = max(abs(release - native)),
                  unresolved = sum(matched_rank != original_rank)), by = model])
write_comparisons(checks, "34k1_predictions.tsv")
stopifnot(all(changed$matched_rank == changed$original_rank))
