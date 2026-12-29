# 30_loops/section_30g_choices.R
# When a candidate moves, does its component still change in the same direction?
# Unit  one connected component within age
# Inputs  30d and 30e lab and audit refits
# Outputs  tables/calls.tsv, transitions.tsv, *_ranking.tsv, changed_choices.tsv.gz
# Working directory  research/R. Rscript 30_loops/section_30g_choices.R
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
output <- "30_loops/tables"
lab <- fread(file.path(output, "lab_loops.tsv.gz"))[mask == "lab"]
fdr_limit <- .05
below_cutoff <- "non_significant"
fields <- c("age", "cluster", "chr1", "start1", "start2", "resolution", "direction", "logFC")

# 30g.1  Keep pairs from the same component together -------------------------
# loop_id is assigned after filtering and changes between datasets. Joining
# on it would align unrelated pairs. Components are specific to an age.
paired_tests <- function(old, alternative) {
    stopifnot(!anyDuplicated(old$cluster), !anyDuplicated(alternative$cluster))
    z <- merge(old[, ..fields], alternative[, ..fields], by = c("age", "cluster"),
               suffixes = c("_source", "_new"), all = TRUE)
    z[, shared := !is.na(direction_source) & !is.na(direction_new)]
    z[, same := shared & resolution_source == resolution_new &
        start1_source == start1_new & start2_source == start2_new]
    z
}
adult <- fread(file.path(output, "adult_refits.tsv.gz"))
adult_comparison <- paired_tests(adult[rule == "historical"], adult[rule == "finest"])
print(adult_comparison[shared & !same & direction_source != direction_new][1])
print(table(adult_comparison$direction_source, adult_comparison$direction_new, useNA = "ifany"))

# 30g.2  Separate changes in position from changes in status -----------------
calls <- transitions <- changes <- list()
for (tp in c("P13", "adult")) {
    fits <- if (tp == "adult") adult else fread(file.path(output, "P13_refits.tsv.gz"))
    former <- fits[rule == "historical"]
    component <- fread(file.path(output, paste0(tp, "_cluster.tsv.gz")))
    component[, direction := cluster_direction]
    for (method in c("historical", "old_choice_bed", "lab", "finest", "singleton", "cluster")) {
        comparison <- if (method == "cluster") component else if (method == "lab") lab[age == tp] else
            fits[rule == method]
        joined <- paired_tests(former, comparison)
        joined[, rule := method]
        key <- paste(tp, method)
        changes[[key]] <- joined[!shared | !same | direction_source != direction_new]
        common <- joined[shared == TRUE]
        source_called <- common$direction_source != below_cutoff
        new_called <- common$direction_new != below_cutoff
        calls[[key]] <- data.table(age = tp, rule = method, n = nrow(comparison),
            up = sum(comparison$direction == "up_in_mutant"),
            down = sum(comparison$direction == "down_in_mutant"),
            common = nrow(common), common_moves = sum(!common$same),
            common_rho = cor(common$logFC_source, common$logFC_new, method = "spearman"),
            common_both = sum(source_called & new_called), source_only = sum(source_called & !new_called),
            new_only = sum(!source_called & new_called),
            both_opposite = sum(source_called & new_called & common$direction_source != common$direction_new))
        for (scope in c("all", "same_position", "changed_position")) {
            chosen <- switch(scope, all = common, same_position = common[same == TRUE],
                             changed_position = common[same == FALSE])
            if (nrow(chosen)) transitions[[paste(key, scope)]] <- chosen[, .(n = .N),
                by = .(age, rule, original = direction_source, retest = direction_new)][, subset := scope]
        }
    }
    # 30g.3  Which resolutions had a complete, comparable set of tests? ------
    # Only one candidate per represented resolution, at least two alternatives
    # and no lost members. The next section also requires a surviving old test.
    all_pairs <- fits[rule == "all"]
    all_pairs[, complete := .N > 1L & .N == n[1] & .N == uniqueN(resolution), by = cluster]
    valid <- all_pairs[complete == TRUE]
    valid[, shape := paste(sort(resolution) / 1000, collapse = ","), by = cluster]
    ranking <- valid[, .(n = .N, p_median = median(PValue), q_hits = sum(FDR < fdr_limit),
                         logfc_abs = median(abs(logFC))), by = .(age, shape, resolution, historical)]
    fwrite(ranking, file.path(output, paste0(tp, "_ranking.tsv")), sep = "\t")
}
decisions <- rbindlist(calls)
print(decisions)
fwrite(decisions, file.path(output, "calls.tsv"), sep = "\t")
fwrite(rbindlist(transitions), file.path(output, "transitions.tsv"), sep = "\t")
fwrite(rbindlist(changes), file.path(output, "changed_choices.tsv.gz"), sep = "\t", na = "NA")
cat("Saved choices and shared-component comparisons to", output, "\n")
