# Rscript verification/contacts/check_35_links.R
# Final biological consistency checks from contacts/code/verify.py,
# evaluated on the recomputed 32 and 35 results. Inspect the effect of
# exact reported PC1 thresholds on every partner sensitivity comparison.
source("verification/contacts/axis_comparison.R")
source("35_partners/partner_choice.R")
out <- "35_partners/tables"
promoters <- "32_promoters/tables"
predictions <- fread(file.path(promoters,"models/predictions_main_full_ridge.tsv.gz"))
scores <- fread(file.path(promoters,"models/model_main_full_ridge.tsv"))
y <- predictions$y
q2 <- vapply(scores$model,function(name) 1 - sum((y - predictions[[name]])^2)/sum((y - mean(y))^2),0)
checks <- list(scores = check_columns(data.table(model = scores$model,q2),scores,
                   "promoter held-out scores", "model", fields = "q2",tolerance = 1e-8))
choice <- fread(file.path(out,"choice_P13_ice_ctrl.tsv"))[subset == "twofold" & outcome == "fraction"]
raw <- fread(file.path(out,"choice_chrom_P13_ice_ctrl.tsv.gz"))[subset == "twofold" & outcome == "fraction"]
cov <- fread(file.path(out,"partner_covariance.tsv"))[subset == "twofold" & outcome == "fraction" & adjustment == "unadjusted"]
n <- sum(raw$anchors)
stopifnot(nrow(choice) == 1L, nrow(cov) == 1L, sum(raw$triples) == 2601998L,choice$triples == sum(raw$triples),
    n == 84721L,choice$anchors == n, abs(choice$win_fraction - sum(raw$weighted_wins)/n) < 1e-8,
    abs(choice$win_fraction - cov$win) < 1e-8,nrow(fread(file.path(promoters,"abc/abc_restored_pairs.tsv.gz"))) == 14457L)

# Integer sums of rounded PC1 values identify the true threshold ties.
# Independently recover every changed assignment from the retained maps.
d <- readRDS(file.path(out,"responses.rds"))
raw_pc <- as.data.table(read_parquet(file.path(axis_retained,"multi25.parquet")))[clean == TRUE & ncg >= 10L]
trio <- function(age,group) rowSums(round(1000 * as.matrix(raw_pc[,paste0(age,"_",group,"_M",1:3),with = FALSE])))
early <- trio("P13","ctrl")
adult <- trio("adult","ctrl")
early_delta <- trio("P13","mut") - early
adult_delta <- trio("adult","mut") - adult
stopifnot(all(raw_pc$chrom == d$chrom),all(raw_pc$start == d$start))
records <- list()
for (tag in panels$tag) {
    for (ch in chromosomes) {
        z <- readRDS(choice_path(tag,ch))
        i <- z$links$center
        left <- z$links$left
        right <- z$links$right
        test <- z$keep$twofold
        agree <- function(v) (sign(v[i]) == sign(v[left])) & (sign(v[i]) == sign(v[right]))
        exact <- list(twofold_same_early_compartment = test & agree(early),
            twofold_same_both_compartments = test & agree(early) & agree(adult),
            twofold_similar_baseline = test & abs(early[left] - early[right]) < 450 &
                                                 abs(adult[left] - adult[right]) < 450,
            twofold_similar_shifts = test & abs(early_delta[left] - early_delta[right]) < 300 &
                   abs(adult_delta[left] - adult_delta[right]) < 300 &
                   abs(d$adult_ub_response[left] - d$adult_ub_response[right]) < 5)
        for (key in names(exact)) stopifnot(all(exact[[key]] == z$exact[[key]]))
    }
    contrasts <- fread(file.path(out,"choices",paste0(tag,"_exact.tsv")))
    contrasts[, panel := tag]
    contrasts[, win_side := sign(win_fraction_exact - .5) != sign(win_fraction_source - .5)]
    contrasts[, range_side := sign(win_low_exact - .5) != sign(win_low_source - .5) |
                             sign(win_high_exact - .5) != sign(win_high_source - .5)]
    contrasts[, mae_side := sign(mae_saved_exact) != sign(mae_saved_source)]
    contrasts[, mae_range_side := sign(mae_low_exact) != sign(mae_low_source) | sign(mae_high_exact) != sign(mae_high_source)]
    records[[tag]] <- contrasts
}
joint <- rbindlist(records)
write_precise(joint,"verification/contacts/35d_exact.tsv")
print(joint[, .(n = .N, max_win = max(abs(delta_win)),max_gain = max(abs(delta_mae)),
    win = sum(win_side),range = sum(range_side),benefit = sum(mae_side),benefit_range = sum(mae_range_side)),by = panel])
print(joint[win_side | range_side | mae_side | mae_range_side,
           .(panel,subset,outcome,win_side,range_side,mae_side,mae_range_side)])
write_comparisons(checks,"35_links.tsv")
