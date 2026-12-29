# 66_noncg/section_66b2_technical_covariates.R
# How much do conversion covariates and software versions change the calls?
# Unit  a gene tested in each of three separate sequence contexts
# Inputs  66a2 count matrices and the 12-digit metadata handoff in 66a1
# Outputs  66_noncg/tables/edge_4.4.0 or edge_4.0.16, one result per model
# Working directory  research/R. Run once in each edgeR environment.
# Rscript 66_noncg/section_66b2_technical_covariates.R
# R_LIBS_USER=/data2/codex/work/retained/noncg/rlib Rscript 66_noncg/section_66b2_technical_covariates.R

source("66_noncg/edge_gene_fit.R")
stopifnot(paste(setEdge, setLimma) %in% c("4.4.0 3.62.1","4.0.16 3.58.1"))
out <- "66_noncg/tables"
folder <- file.path(out, paste0("edge_", setEdge))
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
meta <- read_design(out)
data <- readRDS(file.path(out, "deep_observations.rds"))
contexts <- c("CH","CA","CY")

# 66b2.1  Preserve the original sex term in every design -------------------
# A suffix can capture technical differences without implying paired mice.
# The two pUC19 fits are sensitivities given the anomaly in section 66p.
models <- list(lambda = ~genotype + sex + lambda,
               unadjusted = ~genotype + sex,
               lambda_suffix = ~genotype + sex + lambda + suffix,
               suffix = ~genotype + sex + suffix,
               lambda_depth = ~genotype + sex + lambda + log_mapped,
               plasmid_CH = ~genotype + sex + pUC_CH,
               lambda_plasmid_CG = ~genotype + sex + lambda + pUC_CG)

# 66b2.2  Compare estimates and same-direction significant intersections
# with the lambda model, always at the same coverage gate within a context.
fit_context <- function(context) {
    keep <- data$genes[[paste0(context, "_pass")]]
    observations <- protected_counts(data$counts[[context]], keep, meta$sample_id)
    samples <- copy(meta)
    samples[, lambda := get(paste0("lambda_", tolower(context), "_rate"))]
    output <- data.table(gene_id = observations$ids)
    summaries <- details <- list()
    for (method in names(models)) {
        design <- model.matrix(models[[method]], data = samples)
        rownames(design) <- samples$sample_id
        cat(context, method, nrow(output), "genes and", nrow(design) - ncol(design), "residual df\n")
        fit <- test_genotype(observations, design)
        estimate <- fit$estimates
        if (method == "lambda") base <- estimate
        beta <- estimate$edger_logFC
        q <- estimate$edger_fdr
        significant <- q < .05
        names <- paste0(method, c("_logFC","_FDR"))
        output[, (names) := .(beta, q)]

        # Removing the other columns from genotype isolates its residual
        # variation. A high variance inflation factor signals collinearity.
        other <- design[, colnames(design) != "genotypemut", drop = FALSE]
        genotype <- design[, "genotypemut"]
        vif <- sum((genotype - mean(genotype))^2) / sum(qr.resid(qr(other), genotype)^2)
        inflation <- median(qchisq(estimate$edger_pval, 1, lower.tail = FALSE)) / qchisq(.5, 1)
        summaries[[method]] <- data.table(context, method, n = length(beta), n_positive = sum(beta > 0),
              n_sig_pos = sum(significant & beta > 0), n_sig_neg = sum(significant & beta < 0),
              n_sig_pos_among_lambda_pos = sum(base$edger_fdr < .05 & base$edger_logFC > 0 & significant & beta > 0),
              n_sig_neg_among_lambda_neg = sum(base$edger_fdr < .05 & base$edger_logFC < 0 & significant & beta < 0),
              median_logFC = median(beta), rho_with_lambda = cor(beta, base$edger_logFC, method = "spearman"),
              genotype_vif = vif, lambda_gc = inflation)
        details[[method]] <- list(design = design, estimates = estimate, common = fit$dispersion$common.dispersion,
                                  fit_dispersion = fit$used, df = fit$df)
    }
    saveRDS(details, file.path(folder, paste0(context, "_fits.rds")))
    write_precise(output, file.path(folder, paste0("edge_", context, ".tsv.gz")))
    rbindlist(summaries)
}
# The count denominator differs by context, so never treat CY as a
# subset of CA or use the CH eligibility set for either comparison.
ch <- fit_context("CH")
print(ch)
ca <- fit_context("CA")
cy <- fit_context("CY")
summary <- rbind(ch, ca, cy)
print(summary[method %in% c("lambda","unadjusted")])
write_precise(summary, file.path(folder, "edge_sensitivity.tsv"))
cat("Saved all seven designs in each sequence context to", folder, "\n")
