# 66_noncg/section_66l6_low_GST_changes.R
# Is the prediction gain concentrated in the largest observed GST shifts?
# Unit  one test peak, withheld with its entire chromosome
# Inputs  66l4 combined peak data, 66g2 primary and extra GST assays
# Outputs  tables/GST401_sensitivity{,_gain}.tsv, predictions/GST401_sets.rds
# Working directory  research/R. Rscript 66_noncg/section_66l6_low_GST_changes.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/prediction_inputs.R")
source("66_noncg/chromosome_prediction.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
d <- readRDS(file.path(out,"GST401_inputs.rds"))
merged <- readRDS(file.path(out,"legacy_predictors.rds"))$change$both
fields <- c("row","adult_gst_log","adult_gst_260404_log","GCpct","FDR","nref",paired_columns("adult",pilot_histones))
x <- read_features("GST401",fields)
i <- match(d$row,x$row)
stopifnot(!anyNA(i),!anyDuplicated(x$row))
d <- cbind(d,x[i,!"row"])
np <- reticulate::import("numpy",convert = FALSE)

# 66l6.1  Compare the earlier 5mCG and chromatin predictors with a
# stronger reference including both CG rates, site densities and seven
# changes and levels. Set CG to zero only when no reference CpG exists.
d[, common := fifelse(is.na(cg_coverage),0,cg_coverage)]
for (name in c("adult_mCG_diff","adult_hCG_diff")) {
    delta <- ifelse(d$nref == 0L,0,d[[name]])
    density <- float32(delta*10) * d$nref / d$width
    d[, (paste0(name,c("_full","_sites"))) := .(delta,density)]
}
cg <- c("GCpct","nref","common","n_CAC","adult_mCG_diff_full","adult_mCG_diff_sites",
          "adult_hCG_diff_full","adult_hCG_diff_sites")
updated <- c(cg,paired_columns("adult",pilot_histones))
add <- c("CA_delta","CAC_delta","CTC_delta","CC_delta")
models <- list(old = merged,new = updated,new_CG_only = cg,new_CG_CAC = c(cg,"CAC_delta"),
          old_CAC = c(merged,"CAC_delta"),new_CAC = c(updated,"CAC_delta"),
          new_CA = c(updated,"CA_delta"),CH = add,new_CH = c(updated,add))
compare <- data.table(smaller = c("old","new","new","new","CH"),
                     larger = c("old_CAC","new_CAC","new_CA","new_CH","new_CH"))
predictors <- unique(unlist(models,use.names = FALSE))
use <- which(d$signal_ok & complete.cases(d[,..predictors]))
eligible <- d[use]
print(eligible[,.N,by = group])

# 66l6.2  Start with a common denominator for the test variance
# In the earlier export this fraction used float32 Fold and a single
# precision reduction. The regression itself uses binary64 arithmetic.
single_sum <- function(x) as.numeric(reticulate::py_to_r(np$sum(np$array(x,dtype = "float32"))))
mean_fold <- float32(single_sum(eligible$Fold)/nrow(eligible))
variance <- float32(float32(eligible$Fold - mean_fold)^2)
populations <- with(eligible,list(clean = rep(TRUE,nrow(eligible)),below_threshold = group == "invariant",
        dense = CAC_n >= 10L & CAC_n >= .9*n_CAC,no_Ub = overlap_K119ub == 0L,
        moderate = abs(Fold) <= .5,exact401 = width == 401L,exclude_chr6_8 = !chrom %in% c(6L,8L)))
print(vapply(populations,sum,1L))

# 66l6.3  Refit scaling and coefficients in each restricted population
# Compare the tested Fold, the primary normalized signal, and a GST
# preparation withheld from the original DiffBind measurement.
results <- evidence <- list()
for (response in c("Fold","adult_gst_log","adult_gst_260404_log")) {
    subsets <- if (response == "Fold") names(populations) else c("clean","below_threshold")
    for (name in subsets) {
        include <- which(populations[[name]])
        subset <- eligible[include]
        fit <- crossfit_genome(subset,models,response)
        fraction <- float32(single_sum(variance[include]) / single_sum(variance))
        label <- data.table(outcome = response,subgroup = name,fraction_of_DiffBind_Fold_SS = fraction)
        stats <- prediction_stats(fit$y,fit$predicted,subset$chrom,compare,label,ranks = TRUE)
        key <- paste(response,name)
        results[[key]] <- list(models = stats$summary,gains = stats$gain)
        evidence[[key]] <- list(id = subset$row,models = fit$audit,n = stats$size,
                       errors = stats$squared_errors,variance = stats$omitted_variance)
        print(stats$gain[smaller == "new" & larger == "new_CAC",.(outcome,subgroup,n,
                      fraction_of_DiffBind_Fold_SS,R2_gain,jack_low,jack_high)])
    }
}
saveRDS(list(models = models,included = eligible$row,excluded = d$row[-use],fits = evidence),
        "66_noncg/predictions/GST401_sets.rds")
write_precise(rbindlist(lapply(results,"[[","models")),file.path(out,"GST401_sensitivity.tsv"))
write_precise(rbindlist(lapply(results,"[[","gains")),file.path(out,"GST401_sensitivity_gain.tsv"))
cat("Saved",length(results),"restricted or alternate-outcome tests in",out,"\n")
