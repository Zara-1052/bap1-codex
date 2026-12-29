# 66_noncg/section_66f4_library_tests.R
# Is the average deep EM-seq change robust to the choice of conversion control?
# Unit  one library mean across a prespecified set of individual genes
# Inputs  66a1 QC, 66a2 gene rates, 66f1 panel, 01f donor identities
# Outputs  66_noncg/tables/{global_means.tsv,sex_and_overlap.tsv,donor_update.tsv,
#          library_designs.rds,deep_panel.rds}
# Working directory  research/R. Rscript 66_noncg/section_66f4_library_tests.R

suppressPackageStartupMessages(library(data.table))
source("shared/decimal_input.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
meta <- as.data.table(tsv_decimal(file.path(out, "deep_meta.tsv")))
pilot <- fread(file.path(out, "pilot_qc.tsv"))
gene <- fread(file.path(out,"pilot_genes.tsv.gz"), na.strings = "NA")[analysis == TRUE]
counts <- readRDS(file.path(out,"deep_observations.rds"))
old_pools <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/biomodal/upstream/metadata.csv")
donors <- fread("01_measurements/tables/deep_EM_evoC.tsv")
fields <- c("sample_id","genotype","mapped_X","mapped_Y","total_mapped")

# 66f4.1  Was the apparent pilot replication on different animals? ---------
# The earlier sample sheet named only the batch 1 donors. Keep its
# missing assignments separate from the later workbook-based check.
old <- fread(old_pools, header = TRUE, colClasses = "character")
mice <- unlist(old[sample_id == "mice_pooled", -1, with = FALSE], use.names = TRUE)
roster <- rbindlist(list(deep = meta[, c(fields,"sex"), with = FALSE],
                        pilot = pilot[, ..fields]), fill = TRUE, idcol = "cohort")
roster[, `:=`(Y_over_X = mapped_Y / mapped_X, X_per_1000 = 1000 * mapped_X / total_mapped,
             Y_per_1000 = 1000 * mapped_Y / total_mapped, confirmed_evoC_overlap = NA_character_)]
for (id in pilot$sample_id) {
    number <- sub("^.*_", "", id)
    use <- vapply(strsplit(mice, "-", fixed = TRUE), function(x) number %in% x, TRUE)
    if (any(use)) roster[sample_id == id, confirmed_evoC_overlap := paste(names(mice)[use], collapse = ",")]
}
print(roster[, .(sample_id, cohort, sex, Y_over_X, confirmed_evoC_overlap)])
update <- merge(roster[cohort == "pilot", .(pilot = sample_id, confirmed_evoC_overlap)],
                donors[!is.na(pilot), .(pilot, tag, condition, sex, batch, sample, em_sample)],
                by = "pilot", all = TRUE)
stopifnot(nrow(update) == 4L, all(update$sex == "M"), all(!is.na(update$sample)),
          all(update$em_sample %in% meta$sample_id))
print(update)
write_precise(roster, file.path(out, "sex_and_overlap.tsv"))
write_precise(update, file.path(out, "donor_update.tsv"))

# 66f4.2  The same 19,600 genes contribute to all three contexts -----------
index <- match(gene$gene_id, counts$genes$gene_id)
stopifnot(!anyNA(index), !anyDuplicated(gene$gene_id), !anyDuplicated(gene$row),
          identical(counts$genes$gene_id[index], gene$gene_id))
rates <- lapply(counts$rates, function(y) y[index, ])
for (label in names(rates)) {
    y <- rates[[label]]
    stopifnot(all(is.finite(y)), identical(colnames(y), meta$sample_id))
    if (label == "CH") next
    delta <- rowMeans(y[,5:8]) - rowMeans(y[,1:4])
    stopifnot(max(abs(delta - gene[[paste0(label,"_d_raw")]])) <= 1e-8)
}
groups <- list(all = gene$analysis, long = gene$width >= 50000L,
      long_clean = gene$width >= 50000L & !gene$black & gene$n_same == 0L)
print(vapply(groups, sum, 1L))
saveRDS(list(genes = gene, rates = rates, groups = groups, meta = meta), file.path(out, "deep_panel.rds"))

# 66f4.3  Average genes within library before fitting an eight-row model ---
# CIs use the residual library degrees of freedom. They do not describe
# uncertainty in using the external control to correct endogenous rates.
base <- cbind(intercept = 1, mutant = as.numeric(meta$genotype == "mut"), male = as.numeric(meta$sex == "M"))
rownames(base) <- meta$sample_id
library_estimate <- function(values, design) {
    fit <- lm.fit(design, values)
    stopifnot(fit$rank == ncol(design), fit$df.residual > 0L)
    beta <- fit$coefficients["mutant"]
    se <- sqrt(sum(fit$residuals^2) / fit$df.residual * solve(crossprod(design))["mutant","mutant"])
    half <- qt(.975, fit$df.residual) * se
    data.table(n_library = length(values), df = fit$df.residual, beta_pp = beta, se,
          ci95low = beta - half, ci95high = beta + half,
          ctrl_mean_pp = mean(values[1:4]), mut_mean_pp = mean(values[5:8]))
}
fits <- designs <- list()
for (context in c("CA","CH","CY","excess")) {
    lambda <- 100 * if (context == "excess") meta$lambda_ca_rate - meta$lambda_cy_rate else
                    meta[[paste0("lambda_",tolower(context),"_rate")]]
    models <- list(raw = base, subtract_lambda = base, adjust_lambda = cbind(base, lambda),
            adjust_lambda_suffix = cbind(base, lambda, suffix2 = as.numeric(meta$suffix == 2)),
            adjust_puc19_CH = cbind(base, plasmid = 100 * meta$puc19_ch_rate))
    for (name in names(groups)) {
        keep <- groups[[name]]
        averages <- colMeans(rates[[context]][keep, ])
        for (model in names(models)) {
            target <- if (model == "subtract_lambda") averages - lambda else averages
            design <- models[[model]]
            key <- paste(context, name, model)
            fits[[key]] <- cbind(data.table(context, subset = name, n_gene = sum(keep), model),
                                 library_estimate(target, design))
            designs[[key]] <- list(design = design, target = target)
        }
    }
}
result <- rbindlist(fits)
print(result[subset == "all" & context %in% c("CH","CA")])
write_precise(result, file.path(out, "global_means.tsv"))
saveRDS(designs, file.path(out, "library_designs.rds"))
cat("Saved library means, uncertainty and donor checks in", out, "\n")
