# All nonempty and empty O/E windows, center counts, library keys,
# normalization curves and maximum cross-method discrepancies. Component
# sums over 9 and 6 neighbors allow 2e-12 final rounding, no loosened
# tolerance for exact raw counts or the location of zero cells.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "29_contacts/tables"
prior <- "../investigations/polycomb/results"
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/riegman")
checks <- list()
for (group in c("training","holdout")) {
  a <- readRDS(file.path(out,paste0("pif_contacts_",group,".rds")))
  b <- as.data.table(read_parquet(file.path(study,paste0("lab_contacts_",group,".parquet"))))
  stopifnot(identical(names(a),names(b)),all((a$raw==0)==(b$raw==0)),
            identical(a$key,b$key),identical(a$sample,b$sample),identical(a$method,b$method))
  checks[[group]] <- check_columns(a,b,paste(group,"library contacts"),tolerance=2e-12,
                                   exact=c("raw","coverage"))
  file <- paste0("pif_verified_",group,".tsv")
  ref <- fread(file.path(prior,file))
  checks[[file]] <- check_columns(fread(file.path(out,file)),ref,paste(group,"shared-bin benchmark"),
                                  exact=c("span","matched","total"),tolerance=2e-12)
}
write_comparisons(checks,"29p89.tsv")
