# 35_partners/section_35c_contact_prediction.R
# Does weighting equidistant neighbors by Hi-C improve prediction on unseen chromosomes?
# Unit  one 25 kb bin with at least half the tested distances in each band
# Inputs  34f local measurements and 35b observed and translated partner terms
# Outputs  35_partners/tables/mirror_{models,gain,corr,errors}_{panel}.tsv
#          and tables/mirror/{panel}_design.rds
# Working directory  research/R. Rscript 35_partners/section_35c_contact_prediction.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/partner_prediction.R")
out <- "35_partners/tables"
folder <- file.path(out,"mirror")
d <- regional_bins()
selected <- strsplit(Sys.getenv("MIRROR_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(selected %in% panels$tag))
early <- c(early_state,early_marks,early_dna,early_pc)
adjusted <- unique(c(current_fields,early_dna,early_pc,pc_change,ub_change,k36_change))
early_partners <- names(measurements)[1:12]
histones <- names(measurements)[1:6]
targets <- c(pc_change,"adult_fraction_response","adult_total_response")

# 35c.1  Define a common test set across all models for a given map --------
# Require at least 3/5, 6/12, 10/20 and 20/40 pairs in the four bands.
# No threshold on RNA counts, methylation response or PC1 change enters.
for (tag_name in selected) {
    partners <- readRDS(file.path(folder,paste0(tag_name,".rds")))
    for (field in position_fields) stopifnot(all(partners[[field]] == d[[field]]))
    support <- copy(d[, ..position_fields])
    for (label in names(bands)) {
        n <- partners[[paste0("n_",label)]]
        support[, (label) := n >= length(bands[[label]])/2]
    }
    keep <- Reduce("&",support[,names(bands),with = FALSE])
    support[, eligible := keep]
    x <- d[keep]
    z <- partners[keep]
    cat(tag_name,nrow(x),"retained and",sum(!keep),"omitted centers\n")
    # Compare actual direction, a 250 kb translation and half a
    # chromosome translation to the same unweighted flanking means.
    main <- partner_forecasts(x,z,early,early_partners,targets,"early_predict")
    print(main$gain[model1 == "linear" & model2 == "contact"])
    if (tag_name == "P13_ice_ctrl") {
        saveRDS(list(keys = support[eligible == TRUE,..position_fields],predictions = main$predicted,
                     weights = main$draws),file.path(folder,"early_forecasts.rds"))
    }
    main$predicted <- NULL
    fits <- list(early_predict = main)
    fits$early_histones <- partner_forecasts(x,z,early,histones,targets,"early_histones")
    if (tag_name == "P13_ice_ctrl") {
        fits$early_Polycomb <- partner_forecasts(x,z,early,"eH",targets,"early_Polycomb")
    }

    # 35c.2  Cross DNA batches to avoid comparing a pool with itself ------
    # Use one batch at both flanks, and the other batch at the center.
    # Add adult chromatin and compartment measurements only in the
    # adjusted specification. The spatial direction stays fixed.
    for (outcome in c("fraction","total")) for (batch in 1:2) {
        partner <- paste0(outcome,3L - batch)
        target <- paste0("adult_",outcome,"_batch",batch)
        fits[[paste(target,"early")]] <- partner_forecasts(x,z,early,partner,target,"cross_early")
        fits[[paste(target,"adjusted")]] <- partner_forecasts(x,z,adjusted,partner,target,"cross_adjusted")
    }
    for (table in c("models","gain","corr","errors")) {
        result <- rbindlist(lapply(fits,"[[",table),fill = TRUE)
        write_precise(result,file.path(out,paste0("mirror_",table,"_",tag_name,".tsv")))
    }
    saveRDS(list(support = support,designs = lapply(fits,"[[","design"),weights = main$draws),
            file.path(folder,paste0(tag_name,"_design.rds")))
    cat("Saved partner predictions and error reductions for",tag_name,"\n")
}
