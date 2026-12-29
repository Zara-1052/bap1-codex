# Rscript verification/contacts/check_66q7.R
# Unrounded binary64 OLS differences after log transforms and ordered
# reductions must be below 1e-10. All counts, keys and signs are exact.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
base <- c("method","zone","comparison")
checks <- list()
for (name in c("heldout","added")) {
    file <- paste0("legacy_",name,".tsv")
    x <- fread(file.path(out,file))
    y <- fread(file.path(old,file))
    key <- c(base,if (name == "added") c("smaller","larger") else "model")
    checks[[name]] <- check_columns(x,y,file,key,tolerance = 1e-10,exact = c("n","n_chr_win"))
    if (name == "added") for (field in c("R2_gain","jack_low","jack_high")) {
        sample <- merge(x,y,by = key)
        stopifnot(all(sign(sample[[paste0(field,".x")]]) == sign(sample[[paste0(field,".y")]])))
    }
}
details <- readRDS(file.path(out,"legacy_folds.rds"))
pilot <- fread(file.path(old,"pilot_regions.tsv.gz"),select = c("chr","start","end","feature","row","cre","Fold"))
pilot <- pilot[feature == "GST401" & !cre,.(chr,start,end,row,Fold)]
checks$coordinates <- check_columns(details$coordinates,pilot,"eligible GST",tolerance = 1e-14,exact = c("row","start","end"))
for (fit in details$fits) {
    stopifnot(length(fit$included) == sum(fit$n), !anyDuplicated(fit$included),
              all(fit$included %in% pilot$row))
    for (fold in seq_along(fit$training)) {
        stopifnot(all((fit$training[[fold]]$test_chromosomes - 1L) %% 5L == fold - 1L))
    }
}
write_comparisons(checks,"66q7.tsv")
