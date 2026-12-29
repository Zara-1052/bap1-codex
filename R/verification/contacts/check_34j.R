# Rscript verification/contacts/check_34j.R
# Verify all 34i recorded values and sample IDs when scaling the same
# labels again. Repeat the changed Welch intervals with t.test and
# all label subsets. Compare unrounded sums within 1e-12.
source("verification/contacts/compare.R")
folder <- "34_regional/identity"
out <- file.path(folder,"rescaled")
fixed <- fread(file.path(folder,"models.tsv"))
x <- fread(file.path(out,"models.tsv"))
keys <- c("version","boundary","subset","mark","stage")
checks <- list(check_columns(x[version == "recorded"],fixed[version == "recorded"],"recorded assignment",
           keys,tolerance = 1e-12,exact = c("n_case","n_other","n_ctrl","n_mut","p_perm","n_perm")))
data <- fread(file.path(out,"libraries.tsv"))
independent <- data[,{
    y <- log2(case_mean / other_mean)
    mut <- condition == "mut"
    test <- t.test(y[mut],y[!mut])
    observed <- mean(y[mut]) - mean(y[!mut])
    permutations <- combn(seq_along(y),sum(mut),function(i) mean(y[i]) - mean(y[-i]))
    fit <- lm(y ~ mut)
    ci <- confint(fit)[2,]
    list(contrast = observed,lo = unname(ci[1]),hi = unname(ci[2]),welch_low = test$conf.int[1],
        welch_high = test$conf.int[2],welch_p = test$p.value,n_perm = length(permutations),
        p_perm = mean(abs(permutations) >= abs(observed) - 1e-10))
},by = keys]
checks$allocation <- check_columns(x[stage == "early" & mark %in% c("zac","zub")],independent,"allocations",
                      keys,tolerance = 1e-12,exact = c("n_perm","p_perm"))
before <- readRDS(file.path(folder,"ranks.rds"))
after <- readRDS(file.path(out,"ranks.rds"))
checks$rank <- check_columns(after,before,"recorded ranks",fields = c("chrom","start","end","recorded_zac","recorded_zub"))
write_comparisons(checks,"34j.tsv")
