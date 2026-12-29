source("verification/contacts/architecture.R")
names <- c("boundary_ice.tsv.gz","boundary_raw.tsv.gz")
checks <- lapply(names, verify_architecture, absolute = 1e-12, exact = c("n4","n8","n16"))
for (file in names) {
    measured <- fread(file.path(tables36,file))$FDR
    reference <- fread(file.path(original36,file))$FDR
    checks[[file]] <- check_columns(list(FDR = measured), list(FDR = reference),
                                    paste(file, "FDR"), tolerance = 0, relative = 5.1e-11)
}
write_comparisons(checks, "36j2.tsv")
