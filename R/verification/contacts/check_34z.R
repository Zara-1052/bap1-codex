# Rscript verification/contacts/check_34z.R
# Directly reproduce the genome and developmental consistency tests
# in contacts/code/verify.py with independently regenerated products.
# Revisit the failed 10-digit check before using the round-trip table.
source("verification/contacts/axis_comparison.R")
source("shared/decimal_input.R")
pd <- reticulate::import("pandas",convert = FALSE)
out <- axis_tables
full <- as.data.table(reticulate::py_to_r(pd$read_csv(file.path(out,"axis25_exact.tsv.gz"),
                                       sep = "\t",float_precision = "round_trip")))
rounded <- as.data.table(tsv_decimal(file.path(out,"axis25_minimal.tsv.gz")))
rank_control <- function(x,version) {
    actual <- c(cor(x$total,x$U,method = "spearman"),cor(x$fraction,x$PC,method = "spearman"))
    goal <- c(.419778,.436561)
    data.table(version,outcome = c("total","fraction"),predictor = c("U","PC"),actual,goal,
               distance = abs(actual - goal),passed = abs(actual - goal) <= 2e-6 + 1e-7*abs(goal))
}
rank <- rbind(rank_control(rounded,"initial"),rank_control(full,"round_trip"))
print(rank)
stopifnot(identical(rank$passed,c(TRUE,FALSE,TRUE,TRUE)),
          abs(rank$distance[2] - 7.0772658e-06) < 1e-13, nrow(full) == 87797L,
          sum(full$ncg) == 17587064L, min(full$ncg) >= 10L, all(full$start %% 25000L == 0),
          all(full$end - full$start == 25000L),!anyDuplicated(full,by = c("chrom","start")),
          max(abs(full$mc + full$hmc - full$total)) < 2e-8)
write_precise(rank,"verification/contacts/34z_rounding.tsv")
cells <- full[, .(total = mean(total),mc = mean(mc),hmc = mean(hmc),fraction = mean(fraction),bins = .N),
              by = .(U_quintile = uq,PC_quintile = pq)]
grid <- fread(file.path(out,"axis25_grid.tsv"))
keys <- c("U_quintile","PC_quintile")
checks <- list(grid = check_columns(grid,cells,"25 cells",keys,tolerance = 1e-8,exact = "bins"))
libraries <- fread(file.path(out,"axis_grid_models.tsv"))
for (measure in c("total","mc","hmc","fraction")) {
    estimate <- libraries[measurement == measure, .(U_quintile = U,PC_quintile = P,mean = mean_shift)]
    direct <- grid[, .(U_quintile,PC_quintile,mean = get(measure))]
    checks[[measure]] <- check_columns(estimate,direct,paste("library",measure),keys,tolerance = 1e-8)
}
rna <- fread(file.path(out,"rna_adjust_gains.tsv"))[cohort == "all" & outcome == "fraction" & model1 == "base_RNA"]
mask <- fread(file.path(out,"atac_mask_summary.tsv"))[mask == "full"]
stopifnot(nrow(rna) == 1L,rna$chrom_better == 19L,abs(rna$delta_q2 - .00893768) < 1e-7,all(mask$sites == 14059220L))
companion <- fread("60_composition/tables/lab_check.tsv")
study <- grid[, .(panel = paste0("U",U_quintile,"_P",PC_quintile),n = bins,independent_pp = total)]
checks$composition <- check_columns(study,companion[panel %in% study$panel],"independent classification sum",
                     "panel",fields = names(study),tolerance = 1e-6,exact = "n")

# Replicate the corrected four-corner identities for every adult
# measurement. All five tests use the same counts as their source grid.
all <- fread(file.path(out,"k36_grid.tsv"))[spec == "pooled"]
models <- fread(file.path(out,"k36_grid_models.tsv"))[spec == "pooled" & stage == "adult"]
for (m in models$mark) {
    z <- all[outcome == paste0("adult_",m,"_response")]
    difference <- z[k == 5L & u == 5L,mean] - z[k == 5L & u == 1L,mean] -
                  z[k == 1L & u == 5L,mean] + z[k == 1L & u == 1L,mean]
    stopifnot(abs(difference - models[mark == m,difference]) < 1e-6)
}
three <- fread(file.path(out,"k36_three.tsv"))
weight <- fread(file.path(out,"k36_balance_checks.tsv.gz"))
sample <- fread(file.path(out,"gene_context_samples.tsv"))[
             cohort == "long" & grouping == "k36me2_level" & n_quantiles == 5L & outcome == "deep_CA"]
stopifnot(nrow(three) == 125L,sum(three$bins) == nrow(full),max(abs(weight$range_after)) < 1e-5,
          nrow(sample) == 8L, min(sample[group == "mut",interaction]) > max(sample[group == "ctrl",interaction]))

# The developmental checks span 33f, 33k, 33c and 30e.
path <- "33_compartments/tables"
folds <- fread(file.path(path,"held_folds.tsv"))
for (label in c("all","higher","rest")) {
    q <- folds[subset == label]
    a <- q$held_adult_mut - q$held_adult_ctrl - q$held_young_mut + q$held_young_ctrl
    stopifnot(nrow(q) == 81L,max(abs(a - q$interaction)) < 1e-8)
    if (label == "higher") stopifnot(all(a > 0))
    if (label == "rest") stopifnot(all(a < 0))
}
genes <- fread(file.path(path,"switch_atlas.tsv"))
declining <- genes$control_age < 0 & genes$control_age_padj < .05
retained <- declining & genes$in_A
stopifnot(nrow(genes) == 164L,!anyDuplicated(genes$gene),sum(declining,na.rm = TRUE) == 93L,
          sum(retained,na.rm = TRUE) == 26L,sum(retained & genes$RNA_reversal,na.rm = TRUE) == 7L)
peaks <- fread(file.path(path,"direction_coordinate_sensitivity.tsv"))
directions <- peaks[, .(n = .N,b = uniqueN(bins),positive = uniqueN(n_positive)),by = .(age,direction)]
versions <- fread("verification/contacts/30e_versions.tsv")
stopifnot(all(directions$n == 2L & directions$b == 1L & directions$positive == 1L),
          all(versions[version == "source",diff_calls] == 0L))
cat("All masked, RNA, K36, single-library, developmental and loop identities passed\n")
write_comparisons(checks,"34z.tsv")
