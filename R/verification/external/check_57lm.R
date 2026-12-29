# Rscript verification/external/check_57lm.R
source("verification/external/em_tests.R")
source("57_em/strand_moments.R")
members <- readRDS(file.path(em_tables,"shared_sites.rds"))
detail <- do.call(rbind,lapply(names(members),function(screen) {
  x <- members[[screen]]
  key <- do.call(rbind,strsplit(names(x)," ",fixed=TRUE))
  data.frame(screen,batch=test_batch(screen),group=key[,1],coverage=key[,2],
     sha=vapply(x,function(i) em_hash(i-1L),""),row.names=NULL)
}))
assignment <- c("screen","batch","group","coverage")
product <- c("group","coverage","response","component")
model <- c("group","coverage","term","effect")
# Fit comparisons allow 1e-9 points. Subtraction of two second moments
# up to 10000 points squared uses the source's 1e-7 absolute criterion.
# Normalized ratios allow an added 1e-8 relative for weak denominators.
# Require identical availability and exact signs in every interval.
tests <- list(
 em_membership(detail,"shared",assignment),
 em_test("shared_support","shared",assignment),
 em_test("component_splits","shared",c("screen","batch",model),1e-9,0,character(),c("estimate","M","F")),
 em_test("components","shared",model,1e-9),
 em_test("shared_screens","shared",c("screen","batch",product),1e-7,0,character(),
         c("C","M","shared","delta","delta_on_C","delta_on_M","M_minus_C","change_mean")),
 em_test("shared_unavailable","shared",product),
 em_test("shared","shared",c(product,"measure"),1e-7,1e-8,character(),c("value","lo","hi","batch1","batch2")))
save_comparison(do.call(rbind,tests),"verification/external/57lm.tsv")
