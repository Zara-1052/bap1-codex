# 34_regional/section_34s3_rna_precision.R
# Can measurement error in paired RNA explain the remaining association with PC1?
# Unit  one 25 kb genomic bin measured in all seven pairs of adult libraries
# Inputs  34r1 chromatin predictors and 34s2 pair-specific RNA fields
# Outputs  34_regional/tables/rna_precision{.tsv,_terms.tsv,_moments.rds,
#          _relabel.tsv,_summary.tsv}, and alternate estimates under zero_floor/
# Working directory  research/R. Rscript 34_regional/section_34s3_rna_precision.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/paired_covariance.R")
out <- "34_regional/tables"
floor_folder <- file.path(out,"zero_floor")
dir.create(floor_folder,showWarnings = FALSE)
d <- rna_inputs(out)
inputs <- readRDS(file.path(out,"rna_precision_inputs.rds"))
for (field in bed_keys) stopifnot(all(inputs$keys[[field]] == d[[field]]))
rna <- inputs$features
terms <- dimnames(rna)[[3L]]
orientations <- as.matrix(expand.grid(rep(list(c(-1,1)),7L)))[,7:1]
rownames(orientations) <- apply(orientations,1L,function(s) paste(ifelse(s > 0,"+","-"),collapse = ""))
cat(dim(rna), "bins, sample pairs and terms\n")

# 34s3.1  Follow PC1 and 5hmCG share through the precision adjustment -----
# After projecting out other chromatin variables, the first two columns
# represent PC1 change and the change in 5hmCG share. The mean of pair
# products and the average restricted to distinct pairs estimate different
# quantities if individual animal measurements contain independent noise.
example <- projection_input(d,rna,pc_change)
moments <- projected_moments(example$design,example$values)
print(unadjusted_pair(moments,"fraction"))
print(condition_on_rna(moments,"fraction",pair_terms$spatial))
print(condition_on_rna(moments,"fraction",pair_terms$spatial_level))

# 34s3.2  Check the matrix calculation against explicit regression --------
# Repeat for H2AK119ub and total modification, exchanging which chromatin
# measurement is projected out. Within each pairing, test all RNA terms
# against directly residualized values before evaluating the omissions.
pair_sensitivity <- function(feature,outcome,rna) {
    measurements <- projection_input(d,rna,feature)
    base <- measurements$design
    values <- measurements$values
    gram <- projected_moments(base,values)
    residuals <- lm.fit(base,values)$residuals
    stopifnot(max(abs(gram - crossprod(residuals)/nrow(d))) < 1e-9)
    reliability <- lapply(seq_along(terms),function(i) {
        selected <- 3L + i + (0:6) * 12L
        pairwise <- crossprod(residuals[,selected]) / nrow(d)
        common <- (sum(pairwise) - sum(diag(pairwise))) / (7L * 6L)
        data.table(term = terms[i],variance_mean = mean(pairwise),cross_cov = common,
                   reliability = common/mean(pairwise))
    })
    pooled <- apply(rna,c(1L,3L),mean)
    responses <- values[,c("predictor",outcome)]
    direct <- lm.fit(cbind(base,pooled),responses)$residuals
    estimate <- condition_on_rna(gram,outcome,pair_terms$spatial)[RNA == "measured",partial_r]
    stopifnot(abs(cor(direct[,1],direct[,2]) - estimate) < 1e-10)

    # Omit each pair in the RNA correction, then each chromosome in
    # the entire projection. The chromatin and DNA data do not change
    # merely because one RNA pair is omitted.
    panels <- list(none = precision_panel(gram,outcome,1:7,"none"))
    for (j in 1:7) panels[[paste0("pair",j)]] <-
        precision_panel(gram,outcome,(1:7)[-j],paste0("pair",j))
    for (ch in autosomes) {
        use <- d$chrom != ch
        subset <- projected_moments(base[use, ],values[use, ])
        panels[[ch]] <- precision_panel(subset,outcome,1:7,ch)
    }

    # Exchange the change labels of complete RNA pairs. Some sign
    # combinations yield impossible between-pair variances. Report the
    # exclusion reason before summarizing only valid comparisons.
    before <- unadjusted_pair(gram,outcome)$partial_r
    labels <- list()
    for (i in seq_len(nrow(orientations))) for (design in c("local","spatial")) {
        signs <- orientations[i, ]
        results <- condition_on_rna(gram,outcome,pair_terms[[design]],1:7,signs)
        labels[[paste(i,design)]] <- data.table(outcome,design,actual = all(signs == 1),
            sign = rownames(orientations)[i],RNA = results$RNA,partial_r = results$partial_r,
            attenuation = abs(before) - abs(results$partial_r), reason = results$reason,
            min_eigen = results$min_eigen)
    }
    list(moments = gram,panels = cbind(outcome = outcome,rbindlist(panels)),
        reliability = rbindlist(reliability),labels = rbindlist(labels))
}

# 34s3.3  Separate the original measurement from a rounding sensitivity ---
# The first result uses the raw neighbor differences. As in 34c, the
# alternative sets only negative computed neighbor counts to zero.
for (version in c("recorded","zero_floor")) {
    measurements <- rna
    if (version == "zero_floor") {
        updates <- readRDS(file.path(out,"rna_precision_zero_floor.rds"))
        for (item in updates) measurements[item$rows,,item$terms] <- item$values
    }
    answers <- list()
    for (j in 1:2) {
        pair <- association_pairs[j]
        cat(version,pair$feature,pair$outcome,"\n")
        answers[[pair$predictor]] <- pair_sensitivity(pair$feature,pair$outcome,measurements)
    }
    stats <- rbindlist(lapply(answers,"[[","panels"),idcol = "predictor")
    terms_table <- rbindlist(lapply(answers,"[[","reliability"),idcol = "predictor")
    assignments <- rbindlist(lapply(answers,"[[","labels"),idcol = "predictor")
    summary <- assignments[, {
        observed <- attenuation[actual]
        valid <- attenuation[is.finite(attenuation)]
        list(observed_attenuation = observed, valid_of_128 = length(valid),
             ge_observed = if (is.finite(observed)) sum(valid >= observed - 1e-9) else NA_integer_,
             minimum = min(valid),median = median(valid),maximum = max(valid))
    },by = .(predictor,outcome,design,RNA)]
    print(stats[omit == "none" & design %in% c("none","spatial_level","spatial"),
            .(predictor,outcome,design,RNA,partial_r,slope)])
    print(summary)
    destination <- if (version == "recorded") out else floor_folder
    saveRDS(lapply(answers,"[[","moments"),file.path(destination,"rna_precision_moments.rds"))
    write_precise(stats,file.path(destination,"rna_precision.tsv"))
    write_precise(terms_table,file.path(destination,"rna_precision_terms.tsv"))
    write_precise(assignments,file.path(destination,"rna_precision_relabel.tsv"))
    write_precise(summary,file.path(destination,"rna_precision_summary.tsv"))
    cat("Saved all precision results and invalid cases in",destination,"\n")
}
