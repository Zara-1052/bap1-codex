# Rscript verification/external/check_87fh.R
source("verification/external/activity_compare.R")
tests <- compare_projections("main")
key <- c("model","method","target","term")
tests <- c(tests,check_associations("activity_error",c(key,"omit"),file="activity_error.tsv.gz"),
    check_associations("activity_summary",key),
    check_associations("activity_variances",c("model","term")),
    check_associations("activity_moments",c("model","method","a","b"),file="activity_moments.tsv.gz"))
x <- activity_result("activity_error.tsv.gz")
z <- subset(x,model=="grid" & omit=="all")
tests$demo <- compare_tables(activity_result("grid_slopes.tsv"),z,"single model",key)
support <- subset(activity_result("correction_support.tsv"),method=="repeat")
stopifnot(nrow(support)==18L,sum(support$valid==0L)==7L,all(is.na(x$slope[!x$valid])),
          all(is.finite(x$slope[x$valid])))
cat(nrow(x),"candidate estimates.",sum(x$valid),"valid\n")
save_comparison(do.call(rbind,tests),"verification/external/87fh.tsv")
