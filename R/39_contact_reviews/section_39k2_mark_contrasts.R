# 39_contact_reviews/section_39k2_mark_contrasts.R
# Does collection date explain the strong-site H2AK119ub contrast?
# Unit  one within-library ratio or signed PC1 difference
# Inputs  39k1 measured library summaries
# Outputs  39_contact_reviews/tables/{marks.tsv,ub_by_date.tsv,review_mark_models.rds}
# Working directory  research/R. Rscript 39_contact_reviews/section_39k2_mark_contrasts.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
measurements <- fread(file.path(out,"marks_by_library.tsv"))
keys <- c("assay","stage","reference","mask")

# 39k2.1  First compare H2AK119ub within each measured date ---------------
# The ratio is log₂ strong / ordinary. Compare genotype group means of
# the log values. A negative difference favors a smaller ratio in mutants.
ub <- measurements[assay == "ub" & reference == "adult" & mask == "complete"]
by_date <- dcast(ub,stage + batch ~ condition, value.var = "value", fun.aggregate = mean)
by_date[, contrast := mut - ctrl]
print(by_date)
write_precise(by_date,file.path(out,"ub_by_date.tsv"))

# 39k2.2  Fit a common genotype coefficient with a fixed effect for date --
# Replicate counts are balanced by genotype inside each date. Therefore
# the adjusted coefficient must equal the pooled difference. Equal date
# weighting is a distinct summary when dates contain unequal group sizes.
date_model <- function(data, outcome) {
    observed <- data[[outcome]]
    mutant <- as.integer(data$condition == "mut")
    date <- if (uniqueN(data$batch) == 1L) matrix(1,nrow(data),1L) else model.matrix(~ 0 + factor(batch), data = data)
    design <- cbind(intercept = 1, mutant, date[, -1L, drop = FALSE])
    stopifnot(all(table(data$condition,data$batch)[1L, ] == table(data$condition,data$batch)[2L, ]))
    fit <- lm.fit(design,observed)
    df <- nrow(design) - ncol(design)
    stopifnot(df > 0L, fit$rank == ncol(design))
    variance <- sum(fit$residuals^2) / df
    se <- sqrt(variance * solve(crossprod(design))[2L,2L])
    estimate <- fit$coefficients[2L]
    half <- qt(.975,df) * se
    ctrl <- mean(observed[mutant == 0])
    mut <- mean(observed[mutant == 1])
    stopifnot(abs(estimate - (mut - ctrl)) < 1e-8)
    shifts <- vapply(unique(data$batch),function(label) {
        mean(observed[data$batch == label & mutant == 1]) - mean(observed[data$batch == label & mutant == 0])
    },0)
    result <- data.table(n_ctrl = sum(mutant == 0),n_mut = sum(mutant == 1),ctrl,mut,
       delta = estimate, lo = estimate - half, hi = estimate + half, by_date_mean = mean(shifts),
       n_dates = length(shifts),by_date_min = min(shifts),by_date_max = max(shifts))
    list(summary = result, design = design, observed = observed, coefficients = fit$coefficients,
         tracks = data$track, by_date = shifts, df = df, se = se)
}
# PC1 libraries have one collection stratum per age. An intercept and
# genotype suffice when no second date is represented.
groups <- unique(measurements[, ..keys])
setorderv(groups, keys)
tests <- fits <- list()
for (i in seq_len(nrow(groups))) {
    group <- groups[i]
    data <- measurements[group,on = keys]
    quantities <- if (group$assay == "pc1") c("value","top","other") else "value"
    for (quantity in quantities) {
        fit <- date_model(data,quantity)
        name <- paste(c(as.list(group),quantity),collapse = " ")
        fits[[name]] <- fit
        tests[[name]] <- cbind(group,quantity = quantity,n_top = data$n_top[1L],
                            n_other = data$n_other[1L],fit$summary)
    }
}
results <- rbindlist(tests)
print(results[quantity == "value" & mask == "complete",.(assay,stage,reference,delta,lo,hi,n_dates)])
write_precise(results,file.path(out,"marks.tsv"))
saveRDS(fits,file.path(out,"review_mark_models.rds"))
cat("Saved",nrow(results),"mark comparisons in",out,"\n")
