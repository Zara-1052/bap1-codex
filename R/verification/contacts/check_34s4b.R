# Rscript verification/contacts/check_34s4b.R
# Propagate the 34o1 weighted regression criteria. Preserve missing
# intervals on four-sample panels and on all pilot measurements.
source("verification/contacts/axis_comparison.R")
checks <- list(
    estimates = check_axis_table("balance_RNA_effects.tsv", c("test","mode","outcome"),tolerance = 1e-8,
                                 signs = c("contrast","lo","hi")),
    values = check_axis_table("balance_RNA_samples.tsv", c("test","mode","outcome","sample"),"batch",tolerance = 1e-8))
different <- list()
for (name in c("support","effects","samples")) {
    file <- paste0("balance_RNA_",name,".tsv")
    direct <- fread(file.path(axis_tables,"stable_tail",file))
    historical <- fread(file.path(axis_tables,file))
    keys <- intersect(c("test","mode","outcome","sample"),names(direct))
    stopifnot(identical(direct[, ..keys],historical[, ..keys]))
    for (field in names(direct)) {
        a <- direct[[field]]
        b <- historical[[field]]
        if (!is.numeric(a)) {
            stopifnot(identical(a,b))
            next
        }
        keep <- which(a != b)
        stopifnot(identical(is.na(a),is.na(b)))
        if (length(keep)) different[[paste(name,field)]] <-
            cbind(table = name,historical[keep, ..keys],field = field,
                  original = b[keep], direct_tail = a[keep], difference = a[keep] - b[keep])
    }
}
shift <- rbindlist(different,fill = TRUE)
folds <- fread(file.path(axis_tables,"balance_RNA_folds.tsv"))
print(shift[, .(n = .N,largest = max(abs(difference))),by = .(table,field)])
print(shift[field == "n_high"])
print(folds[, .(largest = max(abs(contrast - direct_tail)),n = sum(contrast != direct_tail))])
stopifnot(max(abs(folds$contrast - folds$direct_tail)) < 1e-9,
          all(abs(shift$difference[shift$field != "n_high"]) < 1e-9),
          all(sign(shift$original) == sign(shift$direct_tail)))
write_precise(shift,"verification/contacts/34s4b_tail.tsv")
write_comparisons(checks,"34s4b.tsv")
