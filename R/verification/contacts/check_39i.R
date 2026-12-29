source("verification/contacts/synthesis_contact_checks.R")
keys <- c("panel","band","scheme")
test <- c(keys, "metric","comparison")
summary <- list(contact_review("by_library.tsv",c(keys,"sample")),
     contact_review("group_ranges.tsv",c("panel","band","age","genotype")),
     contact_review("P13_without_mut_M3.tsv",c("band","scheme")),
     contact_review("contrasts.tsv",test), contact_review("omit_chromosome.tsv.gz",test),
     contact_review("main.tsv",c("panel","band","comparison")),
     contact_review("preference.tsv",c("panel","band","comparison")),
     contact_review("excess.tsv",c(keys,"contrast","comparison")))
for (file in c("contrasts.tsv","excess.tsv")) {
    actual <- fread(file.path(output,file))
    original <- fread(file.path(review,"results",file))
    fields <- if (file == "contrasts.tsv") test else c(keys,"contrast","comparison")
    verdict <- function(x) {
        out <- x[, ..fields]
        out[, `:=`(positive = x$delta_log2 > 0, excludes = x$lo > 0 | x$hi < 0,
                all_lib = x$leave_lib_min > 0 | x$leave_lib_max < 0)]
        if ("leave_chr_min" %in% names(x)) out[, all_chr := x$leave_chr_min > 0 | x$leave_chr_max < 0]
        out
    }
    summary[[file]] <- check_columns(verdict(actual), verdict(original), paste(file,"directions"), fields)
}
write_comparisons(summary,"39i.tsv")
