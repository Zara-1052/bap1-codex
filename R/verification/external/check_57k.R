# Rscript verification/external/check_57k.R
source("verification/external/em_tests.R")
key <- c("assignment","early","measured_batch","depth","group")
stage <- "exchange_3"
members <- readRDS(file.path(em_tables,"exchange_sites.rds"))
labels <- as.data.frame(do.call(rbind,strsplit(names(members)," ",fixed=TRUE)))
names(labels) <- key
labels$sha <- vapply(members,function(i) em_hash(i-1L),"")
labels$assignment <- as.integer(labels$assignment)
# The model inputs are bounded and the condition number is below 100.
# Allow 1e-10 points for QR versus SVD, with all tail decisions exact.
tests <- list(em_membership(labels,stage,key),
  em_test("exchange_screens",stage,key,1e-10,0,"n",c(strand_terms,"male","female")),
  em_test("exchanges",stage,c("assignment","depth","group"),1e-10,0,c("n_min","n_max"),
          c(strand_terms,"male","female")),
  em_test("exchange_counts",stage,c("depth","group","term"),1e-10,0,
          c("at_or_below","abs_at_least","n"),"observed"))
save_comparison(do.call(rbind,tests),"verification/external/57k.tsv")
