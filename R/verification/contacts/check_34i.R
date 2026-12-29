# Rscript verification/contacts/check_34i.R
# Compare both original PC1 assignments at 1e-12 and independently
# recalculate every unequal-sample contrast, allocation and Welch CI.
source("verification/contacts/compare.R")
out <- "34_regional/identity"
folder <- "34_regional/tables"
all <- fread(file.path(out,"models.tsv"))
before <- fread(file.path(folder,"multi25_contrasts.tsv"))
keys <- c("subset","stage","mark")
checks <- list(check_columns(all[version == "recorded" & boundary == "historical"],before,"reported 34e",keys,
               tolerance = 1e-12,exact = c("n_ctrl","n_mut","n_case","n_other","df")))
exact <- fread(file.path(folder,"exact_boundary_effects.tsv"))
after <- c(keys,grep("_exact$",names(exact),value = TRUE))
exact <- exact[,..after]
setnames(exact,sub("_exact$","",names(exact)))
checks$exact <- check_columns(all[version == "recorded" & boundary == "exact"],exact,"exact PC1",keys,
               tolerance = 1e-12,exact = c("n_ctrl","n_mut","n_case","n_other","df"))
lib <- fread(file.path(out,"libraries.tsv.gz"))
branch <- c("version","boundary",keys)
reference <- lib[stage == "early" & mark %in% c("zac","zub"),{
    y <- difference
    use <- condition == "mut"
    t <- t.test(y[use],y[!use])
    delta <- mean(y[use]) - mean(y[!use])
    permutations <- combn(seq_along(y),sum(use),function(i) mean(y[i]) - mean(y[-i]))
    list(contrast = delta,welch_low = t$conf.int[1],welch_high = t$conf.int[2],welch_p = t$p.value,
         n_perm = length(permutations),p_perm = mean(abs(permutations) >= abs(delta) - 1e-10))
},by = branch]
checks$library <- check_columns(all[stage == "early" & mark %in% c("zac","zub")],reference,"direct genotype allocations",
                       branch,tolerance = 1e-12,exact = c("n_perm","p_perm"))
bins <- readRDS(file.path(out,"ranks.rds"))
prior <- readRDS(file.path(folder,"multi25_effects.rds"))
checks$bins <- check_columns(bins,prior[,.(chrom,start,end,recorded_zac = early_zac_response,
                                          recorded_zub = early_zub_response)],"34e rank responses")
corr <- fread(file.path(out,"correlations.tsv"))
ref <- fread(file.path(folder,"multi25_correlations.tsv"))
checks$corr <- check_columns(corr[version == "recorded"],ref[measurement %in% corr$measurement],"PC1 correlations",
                 c("measurement","score"),tolerance = 1e-12,exact = "n")
write_comparisons(checks,"34i.tsv")
