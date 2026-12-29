# 34_regional/section_34t4_histone_precision.R
# Can differences in replicate precision account for the two marks' unequal contributions?
# Unit  an individual histone library at a measured 25 kb position
# Inputs  34t2 ranks, 34n2 pilot DNA, 34r1 RNA design
# Outputs  34_regional/tables/joint_marks_precision.tsv and joint_mark_covariances.rds
# Working directory  research/R. Rscript 34_regional/section_34t4_histone_precision.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/joint_marks.R")
out <- "34_regional/tables"
inputs <- joint_inputs(out)
d <- inputs$data
rna <- readRDS(file.path(out,"rna_adjust_design.rds"))$models$RNA_all
controls <- list(raw = character(), sequence = sequence_fields, chromatin = chromatin_terms,
       chromatin_RNA = c(chromatin_terms,rna),all_levels = c(chromatin_terms,rna,ub_level,k36_level))
groups <- list(all = rep(TRUE,nrow(d)), marked_AB = d$both & d$flip)
signals <- do.call(cbind,lapply(inputs$ranks,function(mark) cbind(mark$ctrl,mark$mut)))
stopifnot(ncol(signals) == 34L)
print(colnames(signals))

# 34t4.1  Estimate noise in the average shift from within-group spread ----
# Fit the covariates separately to every library, retaining only bins
# measured for the current DNA outcome. A group mean has estimated
# variance equal to the sample variance divided by library count.
noise <- function(libraries) {
    residual <- libraries - rowMeans(libraries)
    mean(rowSums(residual^2) / (ncol(libraries) - 1L)) / ncol(libraries)
}
diagnose <- function(profiles, response, version) {
    ub0 <- profiles[,1:6]
    ub1 <- profiles[,7:12]
    k0 <- if (version == "primary") profiles[,13:17] else profiles[,23:28]
    k1 <- if (version == "primary") profiles[,18:22] else profiles[,29:34]
    sampling <- c(noise(ub0) + noise(ub1),noise(k0) + noise(k1))
    shift <- cbind(U = rowMeans(ub1 - ub0), K = rowMeans(k1 - k0))
    covariance <- crossprod(shift) / nrow(shift)
    linked <- as.numeric(crossprod(shift,response)) / nrow(shift)
    target <- mean(response^2)
    reliability <- 1 - sampling / diag(covariance)

    # The sensitivity assumes errors of the two marks and genotypes
    # are independent. Subtract only diagonal noise estimates. Report
    # an invalid covariance rather than using its regression coefficients.
    estimates <- list()
    for (mode in c("observed","adjusted")) {
        m <- covariance
        if (mode == "adjusted") diag(m) <- diag(m) - sampling
        joint <- rbind(cbind(m,linked),c(linked,target))
        minimum <- min(eigen(joint,symmetric = TRUE,only.values = TRUE)$values)
        beta <- alone <- c(NA_real_,NA_real_)
        both <- correlation <- NA_real_
        if (minimum > 0) {
            beta <- solve(m,linked)
            both <- sum(linked * beta) / target
            alone <- linked^2 / diag(m) / target
            correlation <- m[1,2] / sqrt(m[1,1] * m[2,2])
        }
        estimates[[mode]] <- data.table(variance = mode,U_reliability = reliability[1],K_reliability = reliability[2],
            min_eigen = minimum,U_beta = beta[1],K_beta = beta[2],U_single_r2 = alone[1],K_single_r2 = alone[2],
            UK_r = correlation,joint_r2 = both,U_last_r2 = both - alone[2],K_last_r2 = both - alone[1])
    }
    list(table = rbindlist(estimates), noise = sampling, covariance = covariance, linked = linked, target = target)
}

# 34t4.2  Refit across both genomic contexts, with and without pair 4 -----
# These R² values describe a projected sample covariance. They are
# distinct from 34t3's out-of-chromosome performance.
estimates <- moments <- list()
for (context in names(groups)) for (outcome in joint_outcomes) {
    keep <- groups[[context]] & is.finite(d[[outcome]])
    values <- cbind(signals[keep, ], d[[outcome]][keep])
    for (spec in names(controls)) {
        fields <- controls[[spec]]
        x <- matrix(1,nrow(values),1L)
        if (length(fields)) {
            terms <- as.matrix(d[keep, ..fields])
            centered <- sweep(terms,2L,colMeans(terms))
            x <- cbind(x,sweep(centered,2L,pmax(1e-9,sqrt(colMeans(centered^2))),"/"))
        }
        fit <- lm.fit(x,values,tol = max(dim(x)) * .Machine$double.eps)
        z <- fit$residuals
        for (version in c("primary","six")) {
            result <- diagnose(z[,1:34],z[,35],version)
            key <- paste(context,outcome,spec,version)
            estimates[[key]] <- data.table(context,outcome,bins = nrow(z),controls = spec,K_set = version,result$table)
            result$table <- NULL
            moments[[key]] <- c(list(rank = fit$rank,variables = fields),result)
        }
    }
    cat(context,outcome,sum(keep),"bins\n")
}
summary <- rbindlist(estimates)
print(summary[outcome == "adult_total_response" & controls == "all_levels" & K_set == "primary",
       .(context,variance,U_reliability,K_reliability,U_last_r2,K_last_r2)])
write_precise(summary,file.path(out,"joint_marks_precision.tsv"))
saveRDS(moments,file.path(out,"joint_mark_covariances.rds"))
cat("Saved measured and precision-adjusted covariances in",out,"\n")
