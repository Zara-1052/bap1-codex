# Rscript verification/dna/endpoints.R
source("verification/core/compare.R")
ref <- "../reviews/final/coordinates"
new <- "09_endpoint_effects/tables"
checks <- list()
# Same edgeR release and balanced design as in the archive. Allow
# 1e-9 absolute and 1e-10 relative for refits and their derived intervals.
# Classifications, keys, widths, group membership and multiplicity are exact.
for (age in c("adult", "P12")) for (unit in c("genes", "peaks")) {
  label <- paste(age,unit,sep="_")
  for (suffix in c("effects.tsv.gz","calls.tsv","changes.tsv","opposing.tsv",
                   if (unit == "peaks") "enrichment.tsv")) {
    name <- paste(label, suffix, sep = "_")
    keys <- switch(suffix, "effects.tsv.gz" = c("mark","row_id"), "calls.tsv" = c("family","group","mark"),
       "enrichment.tsv" = c("family","subset","mark","group"), "changes.tsv" = "mark", "opposing.tsv" = "field")
    a <- read_tsv(file.path(new,name))
    b <- read_tsv(file.path(ref,name))
    continuous <- intersect(names(b),c("effect","beta","p","q","original_pp","original_q","endpoint_q",
                                  "mean_pp","median_pp","median_abs_pp","mean_abs_pp","max_abs_pp","OR","lo","hi"))
    checks[[name]] <- compare_tables(a, b, name, keys, continuous, 1e-9, 1e-10)
    if (suffix == "effects.tsv.gz") {
      stopifnot(all(a$call == ifelse(a$q < .05, sign(a$beta), 0)))
      previous <- if (age == "adult") paste0(unit,"_sex_batch_models.tsv.gz") else paste0(label,"_exact_models.tsv.gz")
      model <- read_tsv(file.path("08_pool_models/historical",previous))
      model <- model[model$method == "edgeR" & model$mark %in% c("mc","hmc","modc"), ]
      base <- a[a$archived & a$mark %in% model$mark, ]
      link <- match(paste(model$mark,model$source_idx), paste(base$mark,base$source_idx))
      stopifnot(!anyNA(link), max(abs(model$q - base$original_q[link])) < 1e-8)
      cat(label, "direct 08 to 09 original-q discrepancy", max(abs(model$q - base$original_q[link])), "\n")
    }
  }
}
checks$crossings <- compare_tables(file.path(new,"changed_calls.tsv"),file.path(ref,"changed_calls.tsv"),
 "changed",c("stage","unit","row_id","mark"),c("endpoint_q","original_q","original_pp","effect","beta","p","q"),
 atol = 1e-9, rtol = 1e-10)
save_comparison(do.call(rbind, checks), "verification/dna/endpoints.tsv")
