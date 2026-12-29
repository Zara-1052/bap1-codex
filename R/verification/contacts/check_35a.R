# Rscript verification/contacts/check_35a.R
# Compare every stored O/E cell as a float32 value, all six labels
# and the full missingness pattern. Use a 1e-12 allowance only on
# unrounded expectations plus the ten-digit relative file boundary.
source("verification/contacts/rebuilt_references.R")
restored <- reference_directory(35)
source("verification/contacts/axis_comparison.R")
source("35_partners/regions.R")
out <- "35_partners/tables"
prior <- file.path(restored,"band25")
stages <- c("P13","adult")
requested <- Sys.getenv("PARTNER_AGE","both")
if (requested != "both") stages <- match.arg(requested,stages)
checks <- evidence <- probes <- list()
for (age in stages) for (method in c("ice","raw")) {
    file <- paste0("band25_",age,"_",method,".tsv.gz")
    checks[[file]] <- check_axis_table(file,c("age","method","chrom","sample","bp"),tolerance = 1e-12,folder = out)
    for (ch in chromosomes) {
        id <- paste(age,method,ch,sep = "_")
        current <- read_contact(age,method,ch)
        old <- read_npz(file.path(prior,paste0(id,".npz")))
        stopifnot(identical(old$samples,contact_samples),identical(dim(old$observed_expected),dim(current$oe)))
        probes[[id]] <- current$checks
        for (i in 1:6) {
            a <- current$oe[, ,i]
            b <- old$observed_expected[, ,i]
            difference <- abs(a - b)
            mismatch <- is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b)
            first <- which(mismatch,arr.ind = TRUE)
            if (nrow(first)) print(cbind(first[1, ,drop = FALSE],a = a[first[1, ,drop = FALSE]],b = b[first[1, ,drop = FALSE]]))
            evidence[[paste(id,i)]] <- data.table(age,method,chrom = ch,sample = contact_samples[i],
                cells = length(a), missing = sum(is.na(a)), zeros = sum(a == 0,na.rm = TRUE),
                largest = max(difference,na.rm = TRUE),different = nrow(first))
        }
    }
}
suffix <- if (requested == "both") "" else paste0("_",requested)
records <- rbindlist(evidence)
write_precise(records,paste0("verification/contacts/rebuilt/35a_cells",suffix,".tsv"))
write_precise(rbindlist(probes),paste0("verification/contacts/rebuilt/35a_probes",suffix,".tsv.gz"))
print(records[, .(cells = sum(cells),different = sum(different),maximum = max(largest)),by = .(age,method)])
stopifnot(all(records$different == 0))
write_comparisons(checks,paste0("rebuilt/35a",suffix,".tsv"))
