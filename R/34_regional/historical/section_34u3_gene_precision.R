# 34_regional/historical/section_34u3_gene_precision.R
# How did the first attempt to model DNA by histone context fail?
# Unit  one gene-level assay contrast computed in single or double precision
# Inputs  34u1–2, with the same measured regions and group labels
# Outputs  34_regional/historical/gene_float32_{tests,samples}.tsv
# Working directory  research/R. Rscript 34_regional/historical/section_34u3_gene_precision.R
#
# Historical diagnostic. The results for biological interpretation are in 34u2.
# The earlier missing-sex failure is checked separately in verification.

suppressPackageStartupMessages(library(data.table))
source("34_regional/joint_marks.R")
source("34_regional/gene_interaction.R")
folder <- "34_regional/tables"
out <- "34_regional/historical"
inputs <- readRDS(file.path(folder,"gene_context_measurements.rds"))
groups <- readRDS(file.path(folder,"gene_context_groups.rds"))
np <- reticulate::import("numpy",convert = FALSE)

# 34u3.1  Preserve the original single-precision arithmetic ----------------
# The stored fractions were single precision. Multiplication by 100,
# summation of the two marks and library means all rounded before the
# double-precision linear model. Reproduce each of those boundaries.
historical_mean <- function(x) {
    a <- np$ascontiguousarray(x,dtype = "float32")
    array_from_file(np$mean(a, axis = 0L))
}
historical_effect <- function(values,mutant) {
    a <- historical_mean(matrix(values[mutant],ncol = 1L))
    b <- historical_mean(matrix(values[!mutant],ncol = 1L))
    float32(a - b)
}
tests <- samples <- list()
for (key in names(groups)) {
    grouping <- strsplit(key," ",fixed = TRUE)[[1]]
    id <- data.table(cohort = grouping[1L],grouping = grouping[2L],n_quantiles = as.integer(grouping[3L]))
    selected <- groups[[key]]
    corners <- gene_corners(selected$k,selected$u,id$n_quantiles)
    for (stage in c("adult","P12")) {
        mc <- inputs$assays[[paste0(stage,"_mc")]]
        hmc <- inputs$assays[[paste0(stage,"_hmc")]]
        m <- float32(mc$values[selected$row_index, ])
        h <- float32(hmc$values[selected$row_index, ])
        labels <- mc$samples
        mutant <- labels$condition == "mut"
        for (mark in c("mc","hmc","total")) {
            endpoint <- paste(stage,mark,sep = "_")
            x <- switch(mark,mc = m,hmc = h,total = float32(m + h))
            means <- lapply(corners,function(use) historical_mean(x[use, ,drop = FALSE]))
            high <- float32(means$HH - means$HL)
            low <- float32(means$LH - means$LL)
            value <- float32(high - low)
            fit <- regional_model(value,labels)
            setnames(fit,"contrast","interaction")
            effect <- historical_effect(value,mutant)
            discrepancy <- effect - fit$interaction
            # This is the earlier assertion, recorded instead of stopping
            # so each later group also has a diagnostic comparison.
            failed <- abs(discrepancy) > 1e-7 + 1e-7 * abs(fit$interaction)
            name <- paste(key,endpoint)
            tests[[name]] <- cbind(id,outcome = endpoint,fit,direct = effect,
                                    difference = discrepancy,failed = failed)
            samples[[name]] <- cbind(id,outcome = endpoint,
                  data.table(sample = labels$track,high,low,interaction = value))
        }
    }
}
comparison <- rbindlist(tests)
print(comparison[failed == TRUE][1L])
cat(sum(comparison$failed),"comparisons fail the historical assertion if continued\n")
write_precise(comparison,file.path(out,"gene_float32_tests.tsv"))
write_precise(rbindlist(samples),file.path(out,"gene_float32_samples.tsv"))
cat("Saved diagnostic results for both ages under",out,"\n")
