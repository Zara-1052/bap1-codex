# 32_promoters/section_32n2_orientation_context.R
# Does directional contact retain an association with transcription at matched chromatin and DNA?
# Unit  one eligible coding gene measured under each mirror definition
# Inputs  03b gene body profiles, 32j baseline features and 32m mirrored contacts
# Outputs  32_promoters/tables/orientation_adjust_{models,gains,residual}.tsv,
#          orientation_adjust_predictions.rds and orientation_inputs.rds
# Working directory  research/R. Rscript 32_promoters/section_32n2_orientation_context.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/age_effects.R")
source("shared/decimal_input.R")
source("32_promoters/promoter_models.R")
source("34_regional/chromosome_models.R")
setDTthreads(1L)
out <- "32_promoters/tables"
histone <- primary_tracks()
pools <- dna_pools()
source <- readRDS(feature_files(file.path(out, "contacts")))
gene <- read_panel("genes")
key <- c("name", "Ensembl_ID", "chrom", "start", "end")
measurements <- as.data.table(gene[c("name","ensembl","start","end","chrom","ncg","nref")])
setnames(measurements, "ensembl", "Ensembl_ID")

# 32n2.1  Rank each histone track over all measured coding bodies before
# choosing the promoter cohort. The scale is 0 to 1, unlike the regional
# percentiles in chapter 34. DNA changes are measured in percentage points.
for (mark in c("k36me2", "k36me3", "ub", "ac", "me3", "atac", "gst")) {
    labels <- histone[histone$mark == mark & histone$stage == "adult", ]
    labels <- labels[order(labels$condition, labels$replicate), ]
    ranked <- vapply(gene[labels$track], function(x) rank(x, ties.method = "average") / length(x), numeric(nrow(gene)))
    ctrl <- labels$condition == "ctrl"
    measurements[, (paste0(c("rank_","delta_"), mark)) :=
                list(rowMeans(ranked), rowMeans(ranked[, !ctrl] - ranked[, ctrl]))]
}
library <- pools[pools$stage == "adult", ]
library <- library[order(library$condition, library$batch, library$sex), ]
for (mark in c("mc", "hmc")) {
    x <- as.matrix(gene[paste0(library$sample_id, "_", mark)])
    measurements[, (paste0(c("dna_","dna_shift_"), mark)) := list(100 * rowMeans(x), 100 * rowMeans(x[, 5:8] - x[, 1:4]))]
}
stopifnot(!anyDuplicated(measurements, by = key), !anyDuplicated(source, by = key))
mapped <- merge(measurements, source, by = key, sort = FALSE)
eligible <- mapped[ncg >= 10L]
cat(nrow(source), "primary genes,", nrow(mapped), "exact body matches,", nrow(eligible), "with DNA support\n")
# The original comparison used the printed ten-digit contact release.
contact <- as.data.table(tsv_decimal(file.path(out, "orientation_genes_10g.tsv.gz")))
context <- eligible[, !c("adult_lfc","adult_mean","adult_padj","strand","length")]
stopifnot(!anyDuplicated(context, by = c("name", "chrom")))

# 32n2.2  Omit each chromosome for prediction of both the RNA and the
# direction of contact. The residual correlation is then evaluated on
# predictions that used no observations from that chromosome.
models <- gains <- associations <- inputs <- predictions <- list()
for (selection in sort(unique(contact$definition))) {
    previous <- contact[definition == selection]
    x <- merge(previous, context, by = c("chrom", "name"), sort = FALSE)
    cat(selection, nrow(previous), "mirror genes,", nrow(x), "with annotation and DNA\n")
    x[, c("log_count","log_distances","log_ncg","log_nref") :=
          .(log1p(adult_mean), log1p(valid_distances), log1p(ncg), log1p(nref))]
    annotation <- c("log_count","log_distances","log_ncg","log_nref","local_length","mean_ratio")
    promoter <- unique(c(annotation, predictor_names(x, c("local","linear"))))
    body <- c(promoter, predictor_names(x, c("body","domain")))
    chromatin <- c(body, predictor_names(x, c("rank","delta")))
    dna <- c(chromatin, predictor_names(x, "dna"))
    base <- list(annotation = annotation, promoter = promoter, body = body, chromatin = chromatin, DNA = dna)
    expanded <- setNames(lapply(base, function(set) c(set, "ratio_shift")), paste0(names(base), "_contact"))
    specs <- c(base, expanded)
    differences <- data.table(model1 = names(base), model2 = names(expanded))
    result <- regional_accuracy(x, c(adult = "adult_lfc"), specs, differences)
    models[[selection]] <- cbind(result$metrics, selection)
    gains[[selection]] <- cbind(result$changes, selection)
    response <- as.matrix(x[, .(ratio_shift, adult_lfc)])
    held <- chromosome_predictions(x, base, response)
    predictions[[selection]] <- list(gene = x$name, outcome = result$predicted, jointly = held)
    inputs[[selection]] <- list(data = x, models = specs)
    for (name in names(base)) {
        residual <- response - held[[name]]
        associations[[paste(selection, name)]] <- data.table(selection, model = name, genes = nrow(x),
            rho = cor(response[, 1], response[, 2], method = "spearman"),
            resid_rho = cor(residual[, 1], residual[, 2], method = "spearman"),
            partial_r = cor(residual[, 1], residual[, 2]))
    }
}
print(rbindlist(associations))
write_precise(rbindlist(models), file.path(out, "orientation_adjust_models.tsv"))
write_precise(rbindlist(gains), file.path(out, "orientation_adjust_gains.tsv"))
write_precise(rbindlist(associations), file.path(out, "orientation_adjust_residual.tsv"))
saveRDS(predictions, file.path(out, "orientation_adjust_predictions.rds"))
saveRDS(inputs, file.path(out, "orientation_inputs.rds"))
cat("Saved residual correlations and extra-predictor gains in", out, "\n")
