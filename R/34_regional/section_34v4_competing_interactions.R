# 34_regional/section_34v4_competing_interactions.R
# Does the H3K36me2 level remain informative alongside other interactions?
# Unit  a 25 kb bin jointly measured for all endpoints in the current design
# Input  34v1 context table and 34r1 RNA predictors
# Outputs  34_regional/tables/k36_interaction_{models,tests,errors}.tsv and
#          k36_interaction_designs.rds
# Working directory  research/R. Rscript 34_regional/section_34v4_competing_interactions.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/mark_context.R")
out <- "34_regional/tables"
d <- raw_context(out)
rna <- readRDS(file.path(out,"rna_adjust_design.rds"))$models$RNA_all
activity <- c("cov_log","cov_mean","cov_logfold","cov_change","near_100_change","near_500_change",
              "wb_exp","wb_delta","te_exp","te_delta","p12_delta","dev_delta")
candidates <- c(k36_level,k36_change,"adult_k36me3_meanrank","adult_ac_meanrank","adult_atac_meanrank",
                ub_level,"cov_mean","P12_total_pooled","adult_meanpc","gc_frac","adult_me3_meanrank")
np <- reticulate::import("numpy",convert = FALSE)

# 34v4.1  Contrast adding one interaction first with adding it last -------
# Construct products after centering each feature in the current
# population. This is before the joint outcome requirement. Standardize
# each design using only its training chromosomes in the ridge fit.
interaction_models <- function(x,outcomes,additional = character()) {
    modifiers <- c(setdiff(history_fields,ub_change),pc_change,context_fields,additional,activity)
    stopifnot(!anyDuplicated(modifiers))
    linear <- unique(c(modifiers,rna,ub_change))
    design <- x[, c("chrom","start",linear),with = FALSE]
    centered <- function(field) {
        value <- x[[field]]
        average <- reticulate::py_to_r(np$mean(np$array(value)))
        value - average
    }
    shift <- centered(ub_change)
    for (field in c(modifiers,ub_change)) {
        effect <- centered(field)
        design[, (paste0(field,"__quadratic")) := effect^2]
        if (field != ub_change) design[, (paste0(field,"_by_U")) := shift * effect]
    }
    main <- c(linear,paste0(c(modifiers,ub_change),"__quadratic"))
    products <- paste0(modifiers,"_by_U")
    models <- list(main = main,all = c(main,products))
    tests <- list()
    for (field in c(candidates,additional)) {
        interaction <- paste0(field,"_by_U")
        stopifnot(interaction %in% products)
        plus <- paste0("add_",field)
        minus <- paste0("drop_",field)
        models[[plus]] <- c(main,interaction)
        models[[minus]] <- c(main,setdiff(products,interaction))
        tests[[field]] <- model_pairs(c("main",minus),c(plus,"all"))
    }
    comparisons <- rbind(rbindlist(tests),model_pairs("main","all"))
    design[, (outcomes) := x[, ..outcomes]]
    use <- complete.cases(design[, ..outcomes])
    cat(sum(use),"eligible,",sum(!use),"lacking at least one outcome\n")
    fit <- regional_accuracy(design[use],setNames(outcomes,outcomes),models,comparisons,numerical_order = "release")
    list(scores = fit$metrics, changes = fit$changes, errors = fit$errors,
         design = list(models = models,comparisons = comparisons,outcomes = outcomes,
                       keys = x[, .(chrom,start,end)],used = use))
}

# 34v4.2  Compare DNA assays and GST on their common support ---------------
# The interaction of primary interest is H2AK119ub change × H3K36me2
# level. Its last-added value can be small if other products encode
# much of the same variation. The main comparison arose in exploration.
outcomes <- c(context_dna,"all_CAC_diff","all_CC_diff","all_CTC_diff","all_other_CA_diff","adult_gst_response")
main <- interaction_models(d,outcomes)
print(main$changes[model1 == paste0("drop_",k36_level) | model2 == paste0("add_",k36_level),
                   .(model1,model2,outcome,delta_q2,p025,p975)])

# 34v4.3  Change the spatial support or separate adult DNA batches --------
# The masked test replaces the H2AK119ub response as well as removing
# ATAC-near sites from DNA. In the split tests include control levels
# only from the batch that does not supply the current outcome.
away <- d[full_n >= 10L & kept_bp >= 12500L]
away[, adult_ub_response := ub_outside]
fits <- list(main = main, masked = interaction_models(away,c("full_total","far_CAC_diff","far_CC_diff")))
for (batch in 1:2) {
    observed <- paste0(c("adult_total_batch","adult_fraction_batch"),batch)
    control <- paste0(c("adult_total_control","adult_fraction_control"),3L - batch)
    fits[[paste0("batch",batch)]] <- interaction_models(d,observed,control)
}
saveRDS(lapply(fits,"[[","design"),file.path(out,"k36_interaction_designs.rds"))
write_precise(rbindlist(lapply(fits,"[[","scores"),idcol = "source"),file.path(out,"k36_interaction_models.tsv"))
write_precise(rbindlist(lapply(fits,"[[","changes"),idcol = "source"),file.path(out,"k36_interaction_tests.tsv"))
write_precise(rbindlist(lapply(fits,"[[","errors"),idcol = "source"),file.path(out,"k36_interaction_errors.tsv"))
cat("Saved interaction terms, held-out estimates and chromosome support in",out,"\n")
