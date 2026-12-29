# Rscript verification/external/check_57r.R
source("verification/external/em_tests.R")
matches <- readRDS(file.path(em_tables,"balance_weights.rds"))
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
gold <- read_parquet(file.path(work,"retained/em_strands/balance_weights.parquet"))
group <- c("screen","test_batch","case","other","model")
all_fits <- do.call(c,unname(matches))
members <- dplyr::bind_rows(lapply(all_fits,function(x) data.frame(x$info,sha=em_hash(rbind(x$rows-1L,x$case)))))
checks <- list(em_membership(members,"balance",group))
# The Newton stopping score is 2e-7. Require exact support, status,
# predictors and iteration counts. Allow 1e-9 at the final score,
# plus 1e-10 relative on effective sample sizes. A site weight can
# differ by at most 1e-11 after normalization of either arm.
fixed <- c("n_control","n_case","strata","initial_mass","variables","updates","status")
checks$support <- em_test("balance_support","balance",group,1e-9,1e-10,fixed)
active <- Filter(function(x) x$info$model %in% c("level_change","joint"),all_fits)
# Both exports follow the same screen, comparison and model order.
# Verify that order directly rather than sorting millions of rows.
new <- dplyr::bind_rows(lapply(active,function(x) {
  keep <- which(x$weight>0)
  data.frame(x$info,site=x$rows[keep]-1L,treated=x$case[keep],weight=x$weight[keep])
}))
stopifnot(!anyDuplicated(new[c(group,"site")]),all(new$weight>0))
checks$weights <- compare_tables(new,gold,"exported site weights",numeric_fields="weight",atol=1e-11)
cat(nrow(new),"individual nonzero weights with row labels\n")
save_comparison(do.call(rbind,checks),"verification/external/57r.tsv")
