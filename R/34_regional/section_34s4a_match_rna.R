# 34_regional/section_34s4a_match_rna.R
# Can we compare regions with similar nuclear RNA abundance and change?
# Unit  a 25 kb bin assigned by three Hi-C and two histone splits
# Inputs  34o1 chromatin splits, 34q2 RNA and 34r1 regional measurements
# Outputs  34_regional/tables/balance_RNA_{checks.tsv.gz,folds.tsv,weights.rds,
#          support.tsv,design.rds,saturation.tsv.gz}, alternate support under stable_tail/
# Working directory  research/R. Rscript 34_regional/section_34s4a_match_rna.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_inputs.R")
source("34_regional/overlap_weights.R")
out <- "34_regional/tables"
stable <- file.path(out,"stable_tail")
dir.create(stable, showWarnings = FALSE)
d <- rna_inputs(out)
raw <- control_profiles(d,out)
original <- readRDS(file.path(out,"balance_fits.rds"))
for (field in bed_keys) stopifnot(identical(d[[field]],original$keys[[field]]))

# 34s4a.1  Add RNA to the same split-specific cohorts as 34o1 -------------
# The first comparison balances detection and abundance. Then balance
# signed RNA changes as well. For the third include six other chromatin
# changes. The two further tests match one batch's baseline DNA while
# assessing the other batch's response.
levels <- c("cov_mean","cov_log","cov_nonzero","cov_var","cov_mean_sq","cov_log_sq",
    "cov_size","cov_detected","near_100_mean","near_500_mean","wb_exp","wb_n","wb_nearExp","te_exp")
shifts <- c("cov_change","cov_logfold","cov_delta_activity","cov_fold_activity",
    "near_100_change","near_100_interaction","near_500_change","near_500_interaction",
    "wb_delta","wb_nearest","te_delta","te_nearest","p12_delta","dev_delta")
extra <- list(rna_level = levels, rna = c(levels,shifts), rna_markchanges = c(levels,shifts),
    dna_batch1 = c(levels,shifts,"adult_total_control2","adult_fraction_control2"),
    dna_batch2 = c(levels,shifts,"adult_total_control1","adult_fraction_control1"))
print(extra$dna_batch1)
# Inspect one design before fitting. All columns are observed before
# calculating the held batch's DNA effect.
example <- balance_design(d,raw,original$splits[["1 1"]],"P",5L,1L,1L,"baseline",extra$dna_batch1)
print(example$x[1:3,c("adult_pc_base","adult_ub_ctrl","cov_change","adult_total_control2")])

# 34s4a.2  Estimate overlap and report the response on the same weights ---
# Keep per-bin weights even when a high-arm probability rounds to one.
# As in 34o, compute the direct tail separately to quantify that effect.
checks <- estimates <- weights <- support <- fits <- saturation <- list()
for (mode in names(extra)) {
    variant <- if (mode == "rna_markchanges") "plus_changes" else "baseline"
    labels <- if (startsWith(mode,"dna_")) paste0("adult_",dna_marks,"_",sub("^dna_","",mode)) else unname(adult_dna)
    for (subject in c("U","P")) for (band in c(1L,5L)) {
        test <- balance_name(subject,band)
        key <- paste(test,mode,sep = "_")
        current <- list()
        for (pc in 1:3) for (u in 1:2) {
            split <- paste(pc,u)
            id <- paste(key,split)
            fit <- fit_split(d,raw,original$splits[[split]],subject,band,pc,u,variant,extra[[mode]])
            w <- fit$weights
            current[[split]] <- fit
            checks[[id]] <- cbind(subject = subject,band = band,held_pc = pc,held_u = u,mode = mode,fit$checks)
            y <- as.matrix(d[w$row, ..labels])
            estimates[[id]] <- data.table(test,mode,held_PC = pc,held_U = u,outcome = dna_marks,
                high = as.vector(crossprod(w$high,y)),low = as.vector(crossprod(w$low,y)),
                contrast = as.vector(crossprod(w$high - w$low,y)),
                direct_tail = as.vector(crossprod(w$high_tail - w$low,y)))
            tiny <- w[assigned_high == TRUE & high == 0 & high_tail > 0]
            if (nrow(tiny)) saturation[[id]] <- data.table(test,mode,held_pc = pc,held_u = u,
                                                          d[tiny$row, ..bed_keys],tiny)
        }
        fits[[key]] <- lapply(current,function(f) f[c("weights","beta","iterations","deviance_change")])
        w <- average_weights(current,nrow(d))
        weights[[key]] <- w
        support[[key]] <- data.table(test,mode,n_high = sum(w[,"high"] > 0),n_low = sum(w[,"low"] > 0),
                   eff_high = 1/sum(w[,"high"]^2),eff_low = 1/sum(w[,"low"]^2),
                   overlap = sum(pmin(w[,"high"],w[,"low"])))
        cat(key,"effective sizes",round(support[[key]]$eff_high),round(support[[key]]$eff_low),"\n")
    }
}
alternate <- rbindlist(lapply(names(weights),function(key) {
    w <- weights[[key]]
    data.table(support[[key]][, .(test,mode)],n_high = sum(w[,"high_tail"] > 0),n_low = sum(w[,"low"] > 0),
        eff_high = 1/sum(w[,"high_tail"]^2),eff_low = 1/sum(w[,"low"]^2),
        overlap = sum(pmin(w[,"high_tail"],w[,"low"])))
}))
saveRDS(list(keys = d[, ..bed_keys], extra = extra, fits = fits),file.path(out,"balance_RNA_design.rds"))
saveRDS(weights,file.path(out,"balance_RNA_weights.rds"))
write_precise(rbindlist(saturation),file.path(out,"balance_RNA_saturation.tsv.gz"))
write_precise(rbindlist(checks),file.path(out,"balance_RNA_checks.tsv.gz"))
write_precise(rbindlist(estimates),file.path(out,"balance_RNA_folds.tsv"))
write_precise(rbindlist(support),file.path(out,"balance_RNA_support.tsv"))
write_precise(alternate,file.path(stable,"balance_RNA_support.tsv"))
cat("Saved RNA-adjusted weights, diagnostic terms and support in",out,"\n")
