# Rscript verification/contacts/check_contact_reader.R
# Isolated replay of both summary-layer uses after the RING1B index
# adjustment. Use the final reader in both chapters, and require that
# none of its downstream signals or coordinate assignments change.
source("verification/contacts/compare.R")
scratch <- tempfile("contact_reader_")
dir.create(scratch)
measure <- "30_loops/tables"
model <- "31_panels/tables/homer"
reader <- "30_loops/acetylation_signal.R"
cat("Current reader",digest::digest(file=reader,algo="sha256"),"\n")
runs <- list(
    list(section="30_loops/section_30j2_control_acetylation.R",folder=measure,
         inputs=c("membership.tsv.gz","adult_candidates.tsv.gz","adult_anchor_labels.tsv.gz"),
         products=c("ac_source_arms.tsv.gz","ac_signal_by_width.tsv","ac_signal_arms.tsv.gz","ac_grade_input.tsv.gz")),
    list(section="31_panels/section_31b4b_ranked_contacts.R",folder=model,
         inputs="adult_K27ac_ctrl.rds",products=c("summary_sources.tsv","summary_windows.tsv.gz")))
results <- list()
for (case in runs) {
    destination <- file.path(scratch,case$folder)
    dir.create(destination,recursive=TRUE)
    stopifnot(all(file.copy(file.path(case$folder,case$inputs),destination)))
    lines <- readLines(case$section)
    selection <- which(lines==paste0('out <- "',case$folder,'"'))
    stopifnot(length(selection)==1L)
    lines[selection] <- paste0('out <- "',destination,'"')
    label <- file.path(scratch,basename(case$section))
    writeLines(lines,label)
    sys.source(label,envir=new.env(parent=globalenv()))
    for (name in case$products) {
        path <- file.path(case$folder,name)
        prior <- digest::digest(file=path,algo="sha256")
        fresh <- digest::digest(file=file.path(destination,name),algo="sha256")
        results[[name]] <- data.table(path,prior,fresh,identical=prior==fresh)
    }
}
checked <- rbindlist(results)
write_precise(checked,"verification/contacts/contact_reader.tsv")
if (!all(checked$identical)) { print(checked[identical==FALSE]); stop("New summary outputs differ") }
cat("All checked response files and position labels match byte for byte.\n")
