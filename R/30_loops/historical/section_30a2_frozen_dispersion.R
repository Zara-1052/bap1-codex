# 30_loops/historical/section_30a2_frozen_dispersion.R
# Which parts of the original edgeR test can be recovered with its fitted dispersions fixed?
# Unit  one formerly tested VC window per age and nominal resolution
# Input  the six saved edgeR DGE objects from the original ranking analysis
# Output  30_loops/historical/frozen_vc.tsv.gz
# Working directory  research/R in mariner. Rscript 30_loops/historical/section_30a2_frozen_dispersion.R
#
# This downstream reconstruction starts later than 30a. It repeats the test
# with the original library factors and dispersion estimates, then repeats it
# with newly estimated dispersions on exactly the same counts.

suppressPackageStartupMessages({
    library(edgeR)
    library(data.table)
})
setDTthreads(1L)
set.seed(313L)
root <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/loops/outputs")
runs <- c(adult = "250402-late_outputs", P13 = "250831-early_outputs")
libraries <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
output <- "30_loops/historical/frozen_vc.tsv.gz"

# 30a.4  Recover the variance model and retest all observed windows -----------
vc_test <- function(dge, design) {
    fit <- glmQLFit(dge, design, robust = TRUE)
    test <- glmQLFTest(fit, coef = 2)
    topTags(test, n = Inf, sort.by = "none")$table
}
frozen <- list()
for (tp in names(runs)) for (kb in c(5, 10, 25)) {
    folder <- file.path(root, runs[[tp]], sprintf("edgeR_results_res_%dkb", kb), "primary_analysis")
    saved <- readRDS(file.path(folder, "edgeR_dge_object.rds"))
    stopifnot(identical(colnames(saved$counts), libraries),
              all(as.character(saved$samples$group) == rep(c("ctrl", "mut"), each = 3)))
    design <- model.matrix(~group, data = saved$samples)
    fixed <- vc_test(saved, design)
    rebuilt <- DGEList(saved$counts, group = saved$samples$group)
    rebuilt <- calcNormFactors(rebuilt, method = "TMM")
    rebuilt <- estimateDisp(rebuilt, design, robust = TRUE)
    refit <- vc_test(rebuilt, design)
    cat(tp, kb, "kb. Largest library and normalization differences",
        max(abs(rebuilt$samples$lib.size - saved$samples$lib.size)),
        max(abs(rebuilt$samples$norm.factors - saved$samples$norm.factors)), "\n")
    frozen[[paste(tp, kb)]] <- data.table(
        age = tp, kb, old_id = rownames(saved$counts),
        logFC = fixed$logFC, PValue = fixed$PValue, FDR = fixed$FDR, F = fixed$F,
        old_trend = saved$trended.dispersion, new_trend = rebuilt$trended.dispersion,
        old_tag = saved$tagwise.dispersion, new_tag = rebuilt$tagwise.dispersion,
        refit_PValue = refit$PValue, refit_FDR = refit$FDR, refit_logFC = refit$logFC)
}
vc_retest <- rbindlist(frozen)
print(vc_retest[, .(tests = .N, max_trend_change = max(abs(old_trend - new_trend)),
       max_P_change = max(abs(PValue - refit_PValue)),
       calls_changed = sum((FDR < .05) != (refit_FDR < .05))), by = .(age, kb)])
fwrite(vc_retest, output, sep = "\t")
cat("Saved", output, "\n")
