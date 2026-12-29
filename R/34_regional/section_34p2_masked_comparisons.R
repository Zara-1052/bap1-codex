# 34_regional/section_34p2_masked_comparisons.R
# Do the H2AK119ub and PC1 associations remain away from accessible DNA?
# Unit  an eligible 25 kb bin after removing sites and, separately, histone tiles
# Inputs  34f regional responses and 34p1 mask-specific measurements
# Outputs  34_regional/tables/atac_mask_{summary,corners,adjusted,errors}.tsv,
#          atac_mask_groups.rds and atac_mask_undefined.tsv
# Working directory  research/R. Rscript 34_regional/section_34p2_masked_comparisons.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/axis_models.R")
out <- "34_regional/tables"
d <- regional_bins(out)
masked <- readRDS(file.path(out,"atac_mask.rds"))
for (field in c("chrom","start","end")) stopifnot(identical(d[[field]],masked[[field]]))
definitions <- c("summit","full","consensus","combined","intergenic_far","full_cleanub")

# 34p2.1  Keep measurable shares and make exclusions visible ---------------
# All five masks require ten surviving common CpGs. The intergenic
# comparison also encounters a bin where two pools have zero classified
# total. No 5hmCG share can be defined for those pools.
groups <- undefined <- list()
for (name in definitions) {
    label <- if (name == "full_cleanub") "full" else name
    n <- masked[[paste0(label,"_n")]]
    sufficient <- n >= 10L
    defined <- is.finite(masked[[paste0(label,"_fraction")]])
    missing <- which(sufficient & !defined)
    if (length(missing)) {
        undefined[[name]] <- data.table(mask = name, d[missing, .(chrom,start,end)], sites = n[missing])
    }
    # For this last version remeasure H2AK119ub only when at least
    # 12.5 kb of 50 bp tiles remain. Keep the other covariates unchanged.
    eligible <- sufficient & defined
    u <- d$adult_ub_response
    if (name == "full_cleanub") {
        eligible <- eligible & masked$kept_bp >= 12500L
        u <- masked$ub_outside
    }
    group <- data.table(eligible,sufficient,defined,n,uq = NA_integer_,pq = NA_integer_)
    index <- which(eligible)
    group[index, uq := quantile_bins(u[index],5L,FALSE)]
    group[index, pq := quantile_bins(d$adult_change[index],5L,FALSE)]
    groups[[name]] <- group
    cat(name,sum(eligible),"eligible,",sum(n[eligible]),"CpGs\n")
}
print(rbindlist(undefined))
fwrite(rbindlist(undefined),file.path(out,"atac_mask_undefined.tsv"),sep = "\t")
saveRDS(list(keys = d[, .(chrom,start,end)], membership = groups),file.path(out,"atac_mask_groups.rds"))

# 34p2.2  Test direct correlations, extreme corners and prediction ---------
# Rebuild the extreme fifths separately in each population. In the ridge
# comparison add one predictor last, holding out each chromosome in turn.
# Both models include H3K36me2 and the other local covariates.
models <- list(noU = c(adjust_fields,pc_change,k36_change),
               noP = c(adjust_fields,ub_change,k36_change),
               all = c(adjust_fields,ub_change,pc_change,k36_change))
tests <- model_pairs(c("noU","noP"), c("all","all"))
scores <- corners <- comparisons <- errors <- list()
predictors <- c(ub_change,pc_change,k36_change)
for (name in definitions) {
    label <- if (name == "full_cleanub") "full" else name
    targets <- setNames(paste0(label,"_",dna_marks),dna_marks)
    rows <- which(groups[[name]]$eligible)
    x <- cbind(d[rows],masked[rows,unname(targets),with = FALSE])
    if (name == "full_cleanub") x[, adult_ub_response := masked$ub_outside[rows]]
    y <- as.matrix(x[,unname(targets),with = FALSE])
    colnames(y) <- dna_marks
    rho <- cor(as.matrix(x[, ..predictors]),y,method = "spearman")
    scores[[name]] <- data.table(mask = name,predictor = predictors,bins = nrow(y),
                     sites = sum(groups[[name]]$n[rows]), as.data.table(rho))
    cells <- cbind(groups[[name]][rows, .(U = uq,P = pq)],as.data.table(y))
    corners[[name]] <- cells[U %in% c(1L,5L) & P %in% c(1L,5L),
                            c(list(bins = .N),lapply(.SD,mean)),by = .(U,P),.SDcols = dna_marks]
    fit <- regional_accuracy(x, targets, models, tests, numerical_order = "release")
    comparisons[[name]] <- fit$changes
    errors[[name]] <- fit$errors
}
summary <- rbindlist(scores)
print(summary[predictor %in% c(ub_change,pc_change), .(mask,predictor,bins,sites,total,fraction)])
write_precise(summary,file.path(out,"atac_mask_summary.tsv"))
write_precise(rbindlist(corners,idcol = "mask"),file.path(out,"atac_mask_corners.tsv"))
write_precise(rbindlist(comparisons,idcol = "mask"),file.path(out,"atac_mask_adjusted.tsv"))
write_precise(rbindlist(errors,idcol = "mask"),file.path(out,"atac_mask_errors.tsv"))
cat("Saved masked estimates, excluded bins and all chromosome tests in",out,"\n")
