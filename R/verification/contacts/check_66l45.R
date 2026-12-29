# Rscript verification/contacts/check_66l45.R
# Exact IDs, memberships, contexts and decisions. The saved prevalence
# results have nine significant digits. Allow 1e-11 absolute plus 5.1e-9
# relative there. For the unrounded OLS use 1e-10 absolute.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
x <- readRDS(file.path(out,"GST401_inputs.rds"))
y <- read_parquet(file.path(old,"GST401_inputs.parquet"))
checks <- list(check_columns(x,y,"held-out feature matrix",tolerance = 1e-11,
        exact = setdiff(names(y),c("cg_mc_log2fc",grep("_lfc$",names(y),value = TRUE)))))
keys <- list(prevalence = c("subset","group","context","threshold_pp"),
             heldout = c("feature","outcome","method","model"),
             added = c("feature","outcome","method","smaller","larger"))
for (item in names(keys)) {
    file <- paste0("combined_",item,".tsv")
    observed <- fread(file.path(out,file))
    original <- fread(file.path(old,file))
    exact <- grep("^n_|^n$",names(original),value = TRUE)
    key <- keys[[item]]
    checks[[item]] <- check_columns(observed,original,file,key,exact = exact,
                      tolerance = if (item == "prevalence") 1e-11 else 1e-10,
                      relative = if (item == "prevalence") 5.1e-9 else 0)
    z <- merge(observed,original,by = key)
    for (field in intersect(names(original),c("jack_lo","jack_hi","jack_low","jack_high","mean_locus",
                                        "mean_site","R2_gain","rho"))) {
        stopifnot(identical(sign(z[[paste0(field,".x")]]),sign(z[[paste0(field,".y")]])))
    }
}
# The width-audit version required every interval to be 401 bases.
# Recover the first violation from the remade unfiltered genomic inputs.
rows <- readRDS(file.path(out,"combined_intervals.rds"))[feature == "GST401"]
bad <- rows[end-start != 401L,.(row,chr,start,end,width = end-start)]
print(bad[1])
stopifnot(nrow(bad) > 0L,any(grepl("t.end-t.start==401",readLines(file.path(old,"../logs/combined_check.log")),fixed = TRUE)))
write_precise(bad,"verification/contacts/66l4_expected_stop.tsv")
write_comparisons(checks,"66l45.tsv")
