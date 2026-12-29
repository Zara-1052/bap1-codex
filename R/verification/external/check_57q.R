# Rscript verification/external/check_57q.R
source("verification/external/em_tests.R")
members <- readRDS(file.path(em_tables,"empirical_members.rds"))
keys <- c("screen","batch","age_pair","support","group","rule")
table <- dplyr::bind_rows(lapply(members,function(items)
  dplyr::bind_rows(lapply(items,function(x) data.frame(x$id,sha=em_hash(rbind(x$rows-1L,x$reverse)))))))
table$age_pair <- as.integer(table$age_pair)
# The source wrote just a newline when no screen was skipped. R writes
# the keys even for a zero-row exclusion file.
stopifnot(nrow(read_tsv(file.path(em_tables,"empirical_missing.tsv")))==0L,
          file.size(file.path(em_reference,"empirical_missing.tsv"))==1L)
# Oriented averages of measured percentages, then omission differences.
# Allow 1e-9 points. Direction, membership, sample order and counts exact.
tests <- list(em_membership(table,"empirical",keys),
 em_test("empirical_screens","empirical",keys,1e-9,0,c("n","base_n"),
         c("age_gap","age_mean","Bap1_gap","Bap1_mean")),
 em_test("empirical","empirical",c("support","group","rule","measure"),1e-9))
save_comparison(do.call(rbind,tests),"verification/external/57q.tsv")
