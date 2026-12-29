# Match the original 2,000-draw multinomial. Summary and interval
# comparisons allow 1e-10 absolute for double reductions. Numbers of
# centers, qualifying lag pairs, named chromosomes and signals exact.
source("verification/contacts/compare.R")
out <- "29_contacts/tables"
prior <- "../investigations/polycomb/results"
checks <- list()
for (scope in c("training","holdout","all")) {
  file <- paste0("contact_covariance_",scope,".tsv")
  current <- fread(file.path(out,file))
  reference <- fread(file.path(prior,file))
  checks[[scope]] <- check_columns(current,reference,scope,
        exact=c("n","n_pairs","nchr"),tolerance=1e-10)
  stopifnot(identical(sign(current$diff),sign(reference$diff)),
            identical(sign(current$low),sign(reference$low)),identical(sign(current$high),sign(reference$high)))
}
write_comparisons(checks,"29n05.tsv")
