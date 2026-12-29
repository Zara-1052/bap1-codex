# 30_loops/section_30e_refits.R
# Does the apparent Bap1 effect depend on how one resolution wins?
# Unit  one loop per qualifying component, or all candidates for a joint test
# Inputs  30c raw observations at 5, 10 and 25 kb, Cre and blacklist intervals
# Outputs  30_loops/tables/*_refits.tsv.gz, *_cluster.tsv.gz, refit_*.tsv[.gz]
# Working directory  research/R, diffHiC R. Rscript 30_loops/section_30e_refits.R
#
# The old choice uses a previous differential test. Keep that branch for
# comparison only. A finest or singleton choice still depends on initial
# HiCCUPS detection and on the abundance screens in the original libraries.
suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(edgeR)
})
source("30_loops/loop_model.R")
setDTthreads(1L)
set.seed(42021L)
output <- "30_loops/tables"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
cre <- fread(file.path(repos, "mariner_hi-c/tads/cre_artifact_blacklist.bed"), header = FALSE)
blacklist <- fread(file.path(lab, "workdir/Func_annotation_v2/250123blacklist.bed"), header = FALSE)
sample_names <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
genotype <- factor(rep(c("ctrl", "mut"), each = 3), levels = c("ctrl", "mut"))
design <- model.matrix(~genotype)
rownames(design) <- sample_names
fdr_cutoff <- .05
print(design)
cat("edgeR", as.character(packageVersion("edgeR")), "\n")

# 30e.1  Inspect one selection and its excluded rows -------------------------
read_observed <- function(tp, kb) {
    path <- file.path(output, sprintf("%s_%dkb_observed.tsv.gz", tp, kb))
    d <- fread(cmd = paste("gzip -cd", shQuote(path)))
    stopifnot(all(d$age == tp), all(d$resolution == kb * 1000L),
              all(d$chr1 == d$chr2), !anyNA(d$cluster), !anyDuplicated(d$old_id))
    d
}
adult_5kb <- read_observed("adult", 5L)
bed_flags <- flag_loop_arms(adult_5kb, cre, blacklist)
adult_candidates <- adult_5kb[finest == TRUE & !bed_flags$first_mask & !bed_flags$second_mask]
setorder(adult_candidates, cluster, start1, start2)
example <- fit_loop_counts(adult_candidates, sample_names, genotype, design, fdr_cutoff)
cat("Adult 5 kb windows after masks", nrow(adult_candidates), "and after filtering", nrow(example$tests), "\n")
print(example$weak)
print(example$tests[1])

# 30e.2  Change only the candidate rule and coordinate convention -------------
# The fifth specification keeps old choices but fixes the BED boundary.
# Comparing it with historical and finest separates the two decisions.
specifications <- c("historical", "finest", "singleton", "all", "old_choice_bed")
summaries <- factors <- membership <- list()
for (tp in c("adult", "P13")) {
    fitted <- list()
    for (kb in c(5L, 10L, 25L)) {
        d <- read_observed(tp, kb)
        corrected <- flag_loop_arms(d, cre, blacklist)
        historical_flags <- flag_loop_arms(d, cre, blacklist, legacy_start = TRUE)
        for (method in specifications) {
            chosen <- switch(method, historical = d$historical, finest = d$finest,
                singleton = d$n == 1L, all = rep(TRUE, nrow(d)), old_choice_bed = d$historical)
            flags <- if (method == "historical") historical_flags else corrected
            clean <- with(flags, autosome & !first_mask & !second_mask)
            compared <- d[chosen & clean][order(cluster, start1, start2)]
            fit <- if (method == "finest" && tp == "adult" && kb == 5L) example else
                fit_loop_counts(compared, sample_names, genotype, design, fdr_cutoff)
            z <- copy(fit$tests)
            z[, rule := method]
            label <- paste(tp, kb, method)
            fitted[[label]] <- z
            membership[[label]] <- cbind(d[, .(age, resolution, old_id, cluster)], flags,
                data.table(rule = method, chosen, weak = d$old_id %in% fit$weak$old_id,
                           tested = d$old_id %in% z$old_id))
            summaries[[label]] <- data.table(age = tp, kb, rule = method, n_selected = sum(chosen),
                n_mask = sum(chosen & !clean), low = nrow(fit$weak), n_test = nrow(z),
                up = sum(z$direction == "up_in_mutant"), down = sum(z$direction == "down_in_mutant"),
                bcv = fit$bcv)
            print(summaries[[label]])
            factors[[label]] <- data.table(age = tp, kb, rule = method, library = sample_names, fit$scales)
        }
    }
    # Summarize BH within rule across resolutions as a distinct alternative to
    # the per-resolution FDR field. Do not pool tests from different rules.
    tests <- rbindlist(fitted)
    stopifnot(!anyDuplicated(tests[rule != "all", .(rule, cluster)]))
    tests[, bh_age := p.adjust(PValue, "BH"), by = rule]

    # 30e.3  Ask if any measured member of a component changes ---------------
    # For one component use a Bonferroni bound, then BH across components.
    # The leading member supplies its sign. cluster_q determines the call.
    every_pair <- tests[rule == "all"]
    every_pair[, tested_members := .N, by = cluster]
    leading <- every_pair[order(PValue, resolution, start1, start2)][!duplicated(cluster)]
    leading[, cluster_p := pmin(1, tested_members * PValue)]
    leading[, cluster_q := p.adjust(cluster_p, "BH")]
    leading[, cluster_direction := fcase(cluster_q >= fdr_cutoff, "non_significant",
                                         logFC > 0, "up_in_mutant", default = "down_in_mutant")]
    print(leading[, .N, by = cluster_direction])
    fwrite(leading, file.path(output, paste0(tp, "_cluster.tsv.gz")), sep = "\t")
    fwrite(tests, file.path(output, paste0(tp, "_refits.tsv.gz")), sep = "\t")
}
fwrite(rbindlist(membership), file.path(output, "refit_eligibility.tsv.gz"), sep = "\t")
fwrite(rbindlist(summaries), file.path(output, "refit_summary.tsv"), sep = "\t")
fwrite(rbindlist(factors), file.path(output, "refit_libraries.tsv"), sep = "\t")
cat("Saved candidate and component tests, scales and exclusions to", output, "\n")
