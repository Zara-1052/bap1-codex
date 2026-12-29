# Rscript verification/contacts/check_34l5.R
# Independent threshold decisions from rounded per-library PC1. Confirm
# the historical branch before contrasting every recomputed score.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
folder <- file.path(axis_tables,"exact_pc1")
prior <- as.data.table(read_parquet(file.path(axis_retained,"multi25.parquet")))[clean == TRUE & ncg >= 10L]
sums <- function(group) rowSums(round(1000 * as.matrix(prior[, paste0(group,"_M",1:3),with = FALSE])))
early <- sums("P13_ctrl")
adult <- sums("adult_ctrl")
flip <- early > 0 & adult < 0
held <- sums("adult_mut") - adult > 600
changed <- sign(prior$P13_ctrl) != sign(early) | sign(prior$adult_ctrl) != sign(adult) |
    flip != prior$flip | held != prior$held
expected <- data.table(prior[, .(chrom,start,end)],early,adult,flip,held)[changed]
actual <- fread(file.path(folder,"positions.tsv"))
checks <- list(changed = check_columns(actual,expected,"thresholds",c("chrom","start","end")))
write_comparisons(checks,"34l5.tsv")
contrast <- function(old_file, new_file, keys, column) {
    current <- fread(file.path(folder,new_file))
    current[, cohort := 'non_switch']
    archived <- fread(file.path(axis_tables,old_file))
    pairs <- merge(archived,current,by = keys,suffixes = c("_original","_exact"))
    stopifnot(nrow(current) == nrow(pairs))
    a <- pairs[[paste0(column,"_original")]]
    b <- pairs[[paste0(column,"_exact")]]
    pairs[, change := b - a]
    pairs[, sign_change := sign(a) != sign(b)]
    pairs
}
gains <- contrast("age_model_gains.tsv","gains.tsv",c("model1","model2","outcome","cohort"),"delta_q2")
metrics <- contrast("age_models.tsv","models.tsv",c("model","outcome","cohort"),"q2")
gains[, interval_change := sign(p025_original) != sign(p025_exact) | sign(p975_original) != sign(p975_exact)]
metrics[, rho_change := rho_exact - rho_original]
old <- fread(file.path(axis_tables,"axis25_rank.tsv"))
new <- fread(file.path(folder,"ranks.tsv"))
rank <- merge(old,new,by = c("cohort","spec","predictor"),suffixes = c("_original","_exact"))
stopifnot(nrow(rank) == nrow(new))
for (field in c("U","P","K","mc","hmc","total","fraction")) {
    rank[, (paste0(field,"_change")) := get(paste0(field,"_exact")) - get(paste0(field,"_original"))]
}
print(gains[, .(largest = max(abs(change)),sign = sum(sign_change),interval = sum(interval_change))])
print(metrics[, .(largest = max(abs(change)),rank = max(abs(rho_change)))])
print(rank[, .(cohort,predictor,n_original,n_exact,total_change,fraction_change)])
write_precise(gains,"verification/contacts/34l5_gains.tsv")
write_precise(metrics,"verification/contacts/34l5_models.tsv")
write_precise(rank,"verification/contacts/34l5_ranks.tsv")
