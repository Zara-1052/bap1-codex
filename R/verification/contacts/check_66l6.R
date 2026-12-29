# Rscript verification/contacts/check_66l6.R
# Calibrated and withheld GST contrasts require identical IDs, counts,
# fractional denominators, decisions and thresholds. Solver summaries
# allow 1e-10 absolute. The age comparison uses 9-digit earlier fits.
source("verification/contacts/compare.R")
source("shared/measurements.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
keys <- list(GST401_sensitivity = c("outcome","subgroup","model"),
     GST401_sensitivity_gain = c("outcome","subgroup","smaller","larger"),GST_age_contrasts = c("method","earlier"))
checks <- list()
for (name in names(keys)) {
    x <- fread(file.path(out,paste0(name,".tsv")))
    y <- fread(file.path(old,paste0(name,".tsv")))
    # The fraction is a float32 column. Reparse its shortest decimal
    # representation as the stored type, with exact equality required.
    if ("fraction_of_DiffBind_Fold_SS" %in% names(y)) {
        y[, fraction_of_DiffBind_Fold_SS := float32(fraction_of_DiffBind_Fold_SS)]
    }
    checks[[name]] <- check_columns(x,y,name,keys[[name]],tolerance = 1e-10,
               exact = c("n","n_chr_win","fraction_of_DiffBind_Fold_SS"))
    z <- merge(x,y,by = keys[[name]])
    for (field in intersect(names(y),c("R2_gain","jack_low","jack_high","difference","lo","hi"))) {
        stopifnot(identical(sign(z[[paste0(field,".x")]]),sign(z[[paste0(field,".y")]])))
    }
}
# The earlier all-chromosome assertion stopped on the explicit omission
# of chromosomes 6 and 8. All retained chromosome assignments are tested.
saved <- readRDS("66_noncg/predictions/GST401_sets.rds")
metadata <- readRDS(file.path(out,"GST401_inputs.rds"))
trace <- rbindlist(lapply(names(saved$fits),function(id) {
    x <- saved$fits[[id]]
    actual <- metadata[match(x$id,row)]
    counts <- tabulate(actual$chrom,19L)
    stopifnot(all(actual$row == x$id),!anyDuplicated(x$id),all(x$n == counts))
    data.table(comparison = id,n = nrow(actual),chromosomes = sum(counts > 0L),
           earlier_assertion = all(counts > 0L),revised = sum(counts > 0L) >= 2L,
           empty = paste(which(counts == 0L),collapse = ","))
}))
failed <- trace[earlier_assertion == FALSE]
stopifnot(nrow(failed) == 1L,failed$comparison == "Fold exclude_chr6_8",failed$empty == "6,8",
          all(trace$revised),any(grepl("assert (size>0).all()",readLines(file.path(old,"../logs/final_checks.log")),fixed = TRUE)))
write_precise(trace,"verification/contacts/66l6_failed_assertion.tsv")
write_comparisons(checks,"66l6.tsv")
