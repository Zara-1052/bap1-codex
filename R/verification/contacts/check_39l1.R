# Independent minimization and the original check use different solver
# sequences. Require the original 2e-5 agreement against the same target.
# Direct counts, opportunity and uniform expectations use 1e-8.
source("verification/contacts/synthesis_contact_checks.R")
x <- fread(file.path(output,"recount.tsv.gz"))
y <- fread(file.path(review,"checks/recount.tsv.gz"))
id <- c("sample","band","chr_a","chr_b","scheme","panel","which")
tests <- list()
for (key in c("direct","dual")) {
    take <- function(d) {
        selection <- d$band != "trans" & d$which == "conditional"
        d[selection == (key == "dual")]
    }
    a <- take(x)
    b <- take(y)
    # The direct short-pair sum and dense check both record chr19
    # observed counts for the same labels. Retain the duplicate order.
    a[, index := seq_len(.N), by = id]
    b[, index := seq_len(.N), by = id]
    tolerance <- if (key == "dual") 2e-5 else 1e-8
    stopifnot(max(a$error) <= tolerance, max(b$error) <= tolerance)
    tests[[key]] <- check_columns(a,b,key,c(id,"index"),fields = c("original","check","error"),
                             tolerance = tolerance,relative = tolerance)
}
counts <- x[which == "n_pairs"]
stopifnot(all(counts$check == counts$original))
write_comparisons(tests,"39l1.tsv")
