source("verification/contacts/architecture.R")
names <- list.files(original36, "^fine_.*[.]tsv([.]gz)?$")
stopifnot(length(names) == 10L)
write_comparisons(lapply(names, verify_architecture), "36f3.tsv")
