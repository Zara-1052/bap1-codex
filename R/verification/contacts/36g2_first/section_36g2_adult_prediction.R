# 36_architecture/section_36g2_adult_prediction.R
# Does the change in contact distance improve predictions of adult 5hmCG?
# Unit  one held-out megabase, all regions on its chromosome excluded from fitting
# Inputs  36g1 regional measurements and age contrasts
# Outputs  36_architecture/tables/{predict.tsv,predictions.tsv.gz,
#          prediction_inputs.rds,adult_coefficients.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36g2_adult_prediction.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/held_chromosomes.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
d <- features$regions
effects <- features$effects
axes <- features$axes
outcomes <- c("hmc","fraction","total","RNA_sum")
penalty <- 25

# 36g2.1  Define the information available before inspecting predictions --
# The baseline contains pooled Hi-C means and the independent normal
# reference. The more detailed fits also include adult marks and RNA.
# Keep an RNA outcome out of the predictor set when predicting RNA.
sequence <- cbind(logCpG = log(d$cpg), n100 = d$n100, n25 = d$n25)
neighbor <- d[, .(local = neighbor_mean(cpg)), by = chrom]
reference <- cbind(mature = axes$mature, neonatal = axes$neonatal, aged = axes$aged,
           B = d$raw_B14 + d$raw_B56, F = d$raw_F14 + d$raw_F56,
           astrocytes = d$raw_Astm, interneurons = d$raw_MLIm, Purkinje = d$raw_PC2m, oligo = d$raw_Oligm)
marks <- c("ac","ub","me3","atac","k36me2","k36me3")
columns <- list(seq = cbind(sequence, local = neighbor$local), reference = reference,
    pc = feature_columns(effects, "pc", "adult"),
    range = feature_columns(effects, "u10_near", "adult"),
    trans = feature_columns(effects, "trans_near", "adult"),
    RNA = feature_columns(effects, c("RNA_sum","RNA_sub"), c("base","adult")),
    chromatin = feature_columns(effects, marks, c("base","adult")),
    baselineHiC = feature_columns(effects, c("pc","u10_near","trans_near"), c("base","P12avg")))
backgrounds <- list(static = c("seq","reference","baselineHiC"),
                    marks = c("seq","reference","baselineHiC","chromatin"),
                    full = c("seq","reference","baselineHiC","chromatin","RNA"))
additions <- list(null = character(), pc = "pc", range = "range", trans = "trans",
                  pc_trans = c("pc","trans"), all = c("pc","range","trans"))
stopifnot(identical(d$chrom, neighbor$chrom), all(vapply(columns, function(x) all(is.finite(x)), TRUE)))

# 36g2.2  Follow an adult 5hmCG prediction through a held-out chromosome ---
# The intercept is the training mean. Center and scale using that same
# training set, then recover one prediction from the saved coefficients.
inspect <- do.call(cbind, columns[backgrounds$static])
y <- effects$hmc$adult
usable <- is.finite(y)
primary <- ridge_by_chromosome(y[usable], inspect[usable, ], d$chrom[usable], penalty)
first <- which(usable)[1L]
fit <- primary$coefficients[held == d$chrom[first]]
direct <- fit$intercept[1] + sum(fit$coefficient * (inspect[first, ] - fit$center) / fit$scale)
stopifnot(abs(direct - primary$prediction[1L]) < 1e-12)
print(data.table(idx = d$idx[first], chromosome = d$chrom[first], observed = y[first], predicted = direct))

# 36g2.3  Add the genotype contrasts individually and jointly -------------
# The denominator of Q² is fixed across additions for the same response.
# The nonlinear sensitivity applies to the share and the classified sum
# under the static and full backgrounds. No fold uses its own outcome.
predictions <- data.table(idx = d$idx)
details <- summary <- list()
for (target in outcomes) {
    y <- effects[[target]]$adult
    ok <- is.finite(y)
    denominator <- sum((y[ok] - mean(y[ok]))^2)
    for (background in names(backgrounds)) {
        base <- backgrounds[[background]]
        if (target == "RNA_sum" && "RNA" %in% base) next
        for (model in c("ridge","tree")) {
            if (model == "tree" && (target %in% c("hmc","RNA_sum") || background == "marks")) next
            for (addition in names(additions)) {
                formula <- c(base, additions[[addition]])
                x <- do.call(cbind, columns[formula])[ok, , drop = FALSE]
                fit <- if (model == "ridge") {
                    ridge_by_chromosome(y[ok], x, d$chrom[ok], penalty)
                } else {
                    boost_by_chromosome(y[ok], x, d$chrom[ok])
                }
                key <- paste(target, background, model, addition, sep = "_")
                loss <- (fit$prediction - y[ok])^2
                if (addition == "null") starting_loss <- loss
                values <- rep(NA_real_, nrow(d))
                values[ok] <- fit$prediction
                set(predictions, j = key, value = values)
                if (model == "ridge") details[[key]] <- cbind(fit = key, fit$coefficients)
                summary[[key]] <- data.table(response = target, baseline = background, model, addition,
                 bins = sum(ok), Q2 = 1 - sum(loss) / denominator, increment = sum(starting_loss - loss) / denominator)
            }
            cat(target, background, model, "held out all", uniqueN(d$chrom[ok]), "chromosomes\n")
        }
    }
    set(predictions, j = target, value = y)
}
scores <- rbindlist(summary)
print(scores[response == "hmc" & baseline == "full"])
saveRDS(list(idx = d$idx, chrom = d$chrom, columns = columns, outcomes = outcomes, penalty = penalty,
             backgrounds = backgrounds, additions = additions), file.path(out, "prediction_inputs.rds"))
write_precise(scores, file.path(out, "predict.tsv"))
write_precise(predictions, file.path(out, "predictions.tsv.gz"))
write_precise(rbindlist(details), file.path(out, "adult_coefficients.tsv.gz"))
cat("Saved", nrow(scores), "prediction comparisons in", out, "\n")
