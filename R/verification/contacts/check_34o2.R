# Rscript verification/contacts/check_34o2.R
# Exact support and interval directions. 1e-8 for propagation of fit
# differences, with the same rounding term as for the 34o1 comparison.
source("verification/contacts/axis_comparison.R")
specs <- list(support = c("test","mode"), effects = c("test","mode","outcome"),
              samples = c("test","mode","outcome","sample"), pilot = c("test","mode","outcome"))
checks <- differences <- list()
for (name in names(specs)) {
    path <- paste0("balance_",name,".tsv")
    keys <- specs[[name]]
    checks[[name]] <- check_axis_table(path, keys, exact = c("n_high","n_low","batch"), tolerance = 1e-8,
              signs = c("contrast","library_ci_low","library_ci_high","chrom_low","chrom_high"))
    x <- fread(file.path(axis_tables,path))
    y <- fread(file.path(axis_tables,"stable_tail",path))
    stopifnot(identical(x[, ..keys], y[, ..keys]))
    for (field in setdiff(names(x),keys)) {
        if (!is.numeric(x[[field]])) {
            stopifnot(identical(x[[field]], y[[field]]))
            next
        }
        changed <- which(x[[field]] != y[[field]])
        if (length(changed)) {
            differences[[paste(name,field)]] <- cbind(table = name, x[changed, ..keys], field = field,
                supplied_order = x[[field]][changed], direct_tail = y[[field]][changed],
                difference = y[[field]][changed] - x[[field]][changed])
        }
    }
}
shift <- rbindlist(differences, fill = TRUE)
write_precise(shift,"verification/contacts/34o2_tail.tsv")
print(shift[, .(n = .N, largest = max(abs(difference))),by = .(table,field)])
print(shift[field == "n_high"])
stopifnot(all(sign(shift$supplied_order) == sign(shift$direct_tail)),
          all(abs(shift$difference[shift$field != "n_high"]) <= 1e-9))
write_comparisons(checks,"34o2.tsv")
