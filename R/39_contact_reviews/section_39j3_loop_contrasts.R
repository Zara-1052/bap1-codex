# 39_contact_reviews/section_39j3_loop_contrasts.R
# Do short Polycomb loop candidates strengthen beyond a general local shift?
# Unit  a set of nominated pixels measured in each of twelve independent libraries
# Inputs  39j2 short contact blocks, 39i1 all-pair log ratios
# Outputs  39_contact_reviews/tables/{loops_by_library.tsv,short_loops.tsv,
#          loop_differences.tsv,loop_comparisons.rds} and corrected loop_bed/ versions
# Working directory  research/R. Rscript 39_contact_reviews/section_39j3_loop_contrasts.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/library_preferences.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
folders <- c(lab = out, bed = file.path(out,"loop_bed"))
common <- fread(file.path(out,"by_library.tsv"))[band == "short"]
comparisons <- c("ordinary","hub","all","both_CTCF_other","both_Enh")
metrics <- c("preference","margins","enrichment")
keys <- c("selection","panel","scheme","metric")

# 39j3.1  Compute within-library ratios and whole-chromosome omissions -----
# Pool counts over all chromosomes before taking a logarithm. A P13
# nomination can be tested in independent adult data and conversely.
for (version in names(folders)) {
    folder <- folders[[version]]
    blocks <- fread(file.path(folder,"loop_blocks.tsv.gz"))
    stopifnot(!anyDuplicated(blocks,by = c("sample","panel","selection","scheme","chrom")))
    aggregate <- list()
    for (chr in c("none",autosomes)) {
        values <- blocks[chrom != chr, .(n_pairs = sum(n_pairs), observed = sum(observed),
             uniform = sum(uniform), conditional = sum(conditional)),
             keyby = .(selection,panel,scheme,sample)]
        estimates <- contact_ratios(values)
        if (chr == "none") {
            main <- copy(estimates)
            write_precise(main,file.path(folder,"loops_by_library.tsv"))
        }
        estimates[, omit := chr]
        aggregate[[chr]] <- estimates
    }
    scores <- melt(rbindlist(aggregate),id.vars = c("selection","panel","scheme","sample","omit"),
                  measure.vars = measures,variable.name = "metric",variable.factor = FALSE)
    wide <- dcast(scores,selection + panel + scheme + metric + omit ~ sample,value.var = "value")
    estimates <- omission_comparisons(wide, keys)
    summary <- estimates$effects
    setnames(summary, c("leave_chr_min","leave_chr_max"),c("omit_chr_min","omit_chr_max"))
    print(summary[panel == "both_PC" & scheme == "balanced" & comparison == "adult",
                  .(selection,metric,pct,pct_lo,pct_hi)])
    write_precise(summary,file.path(folder,"short_loops.tsv"))

    # 39j3.2  Directly compare loop subsets within the same library --------
    # A difference between two estimated shifts needs its own interval.
    # Retain the dependence by subtracting the reference log ratio before
    # fitting any group means. Strong and ordinary use all short pairs.
    rows <- list()
    for (stage in c("P13","adult")) for (mode in c("raw","balanced")) {
        loop <- main[selection == stage & scheme == mode]
        selected <- loop[panel == "both_PC"]
        selected <- selected[match(review_samples,sample)]
        for (other in comparisons) {
            ref <- if (other %in% c("ordinary","hub")) common[scheme == mode & panel == other] else loop[panel == other]
            ref <- ref[match(review_samples,sample)]
            stopifnot(identical(selected$sample, review_samples), identical(ref$sample, review_samples))
            for (metric in metrics) {
                diff <- selected[[metric]] - ref[[metric]]
                row <- data.table(selection = stage, scheme = mode, ref = other, metric)
                rows[[length(rows)+1L]] <- cbind(row, as.data.table(as.list(setNames(diff, review_samples))))
            }
        }
    }
    tests <- rbindlist(rows)
    differences <- rbindlist(lapply(rownames(review_changes), function(name) {
        result <- library_comparison(as.matrix(tests[, ..review_samples]), name)
        cbind(tests[, .(selection, scheme, ref, metric)],result)
    }))
    print(differences[comparison == "adult" & scheme == "balanced" & metric == "preference",
                      .(selection,ref,pct,pct_lo,pct_hi)])
    write_precise(differences,file.path(folder,"loop_differences.tsv"))
    saveRDS(list(samples = wide, omissions = estimates$omissions, comparisons = tests),
            file.path(folder,"loop_comparisons.rds"))
    cat("Saved", version,"loop effects in",folder,"\n")
}
