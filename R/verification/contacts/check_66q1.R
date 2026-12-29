# Rscript verification/contacts/check_66q1.R
# Verify all retained labels, classes, measurements and their directional
# correction by an independent endpoint-count implementation.
source("verification/contacts/compare.R")
path <- "66_noncg/tables/legacy56"
lab <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
historical <- fread(file.path(lab,"56_mecp2_peak_annotated.tsv"), na.strings = "NA")
data <- readRDS(file.path(path,"dmr_assignments.rds"))
current <- data$summary
old <- fread(file.path(lab,"56_mecp2_peak_dmr_crosstab.tsv"))
counts <- fread(file.path(path,"dmr_table.tsv"))
checks <- list(
    check_columns(current[, .(Chr,Start,End,Fold,FDR,mecp2_class,dmr_overlap = original)],
         historical, "all previous calls", fields = c("Chr","Start","End","Fold","FDR","mecp2_class","dmr_overlap"),
         tolerance = 1e-13, exact = c("Start","End")),
    check_columns(counts[version == "original"],old,"earlier cross-tabulation",c("mecp2_class","dmr_overlap")))
intervals <- data$genes
# Count all starts no later than a query end, less all ends before
# its start. Here a ratio below one denotes hypomethylation.
counts_for <- function(take, shift, right) {
    answer <- integer(nrow(current))
    for (ch in unique(current$Chr)) {
        q <- which(current$Chr == ch)
        g <- intervals[chr == ch & take]
        answer[q] <- findInterval(current$End[q], sort(g$start + shift)) -
                     findInterval(current$Start[q], sort(g$end + right), left.open = TRUE)
    }
    answer
}
for (name in c("corrected","bed","gtf")) {
    shift <- as.integer(name != "corrected")
    right <- as.integer(name == "gtf")
    up <- counts_for(intervals$mod_fold_change > 1, shift, right)
    down <- counts_for(intervals$mod_fold_change < 1, shift, right)
    label <- ifelse(up > 0, "Hyper-DMR", ifelse(down > 0, "Hypo-DMR", "No CG DMR"))
    tests <- data[[name]]
    checks[[name]] <- check_columns(data.table(up,down,label),
              data.table(up = tests$gain, down = tests$loss, label = tests$labels), name)
}
candidate <- fread(file.path(lab,"56_mecp2_peak_noncg_candidates.tsv"),na.strings="NA")
joined <- current[candidate, on = .(Chr,Start,End)]
stopifnot(nrow(joined) == nrow(candidate), !anyNA(joined$input_row))
print(joined[, .N, by = .(original,corrected)])
record <- current[, .(n = .N, reclassified = sum(original != corrected),
             mixed = sum(both), left_edge = sum(corrected != bed), gtf_shift = sum(corrected != gtf)), by = mecp2_class]
record <- rbind(record, joined[, .(mecp2_class = "Non-CG Candidate", n = .N, reclassified = sum(original != corrected),
             mixed = sum(both), left_edge = sum(corrected != bed), gtf_shift = sum(corrected != gtf))])
write_precise(record,"verification/contacts/66q1_impact.tsv")
write_comparisons(checks, "66q1.tsv")
