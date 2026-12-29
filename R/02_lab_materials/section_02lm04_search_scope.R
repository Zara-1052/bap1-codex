# 02_lab_materials/section_02lm04_search_scope.R
# What could an experiment name search actually exclude?
# Unit: a filename occurrence in one of the original named assay directories.
# Input: approved laboratory paths only. No file contents are read.
# Outputs: root status, counts by directory and matching filenames.
# Working directory: research/R
# Rscript 02_lab_materials/section_02lm04_search_scope.R

suppressPackageStartupMessages(library(dplyr))
out <- "02_lab_materials/tables"
lab <- c("/data/rs_256", "/data2/rs_256", "/media/rs_256")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
assays <- c("fastq", "atac_fastq", "human_fastq", "human_workdir",
            "workdir/aligned.aug10", "workdir/DPA/samplesheets", "atac_workdir/aligned.aug10",
            "genomewide_plots", "normalization", "rnaseq", "emseq_fastq", "emseq_workdir")
folders <- c("bigwig", "early-tp", "sdsc", "hic", "new", "quant_CG_adult")
patterns <- c(Emx1 = "251216|Emx1|Sun1|forebrain|INTACT", Dnmt3a = "Dnmt3",
              human = "NGN2|L49P|H169R|Leu49|His169|Kury|iPSC|iNeuron|Bap1.*human|human.*Bap1")

# 1. An unavailable root cannot establish the absence of a sample.
# Distinguish that case from an existing directory with zero matches.
paths <- c(unlist(lapply(lab, file.path, assays)), file.path(repos, folders))
roots <- data.frame(directory = paths, available = dir.exists(paths))
print(table(roots$available))
data.table::fwrite(roots, file.path(out, "search_scope.tsv"), sep = "\t")

# 2. Keep hidden files but exclude hidden and setup folders. Do not
# descend through links. Preserve repeated filenames in different folders.
file_names <- function(folder) {
    if (file.access(folder, 4L) != 0L) stop("Unreadable directory ", folder)
    entries <- list.files(folder, all.files = TRUE, full.names = TRUE, no.. = TRUE)
    subfolder <- dir.exists(entries)
    exclude <- startsWith(basename(entries), ".") |
        basename(entries) %in% c("preflight", "bioinfo-resources") | nzchar(Sys.readlink(entries))
    more <- unlist(lapply(entries[subfolder & !exclude], file_names), use.names = FALSE)
    c(entries[!subfolder], more)
}
listed <- lapply(roots$directory[roots$available], function(folder) {
    files <- file_names(folder)
    data.frame(directory = rep(folder, length(files)), path = files)
})
files <- bind_rows(listed)
for (group in names(patterns)) {
    files[[group]] <- grepl(patterns[[group]], basename(files$path), ignore.case = TRUE, perl = TRUE)
}

# 3. A name match establishes a lead for identity checks only. A missing
# filename cannot rule out a differently labelled or remotely stored assay.
hits <- files %>% filter(Emx1 | Dnmt3a | human)
observed <- files %>% group_by(directory) %>%
    summarise(files = n(), Emx1 = sum(Emx1), Dnmt3a = sum(Dnmt3a), human = sum(human), .groups = "drop")
counts <- roots %>% filter(available) %>% select(directory) %>%
    left_join(observed, by = "directory", relationship = "one-to-one") %>%
    mutate(across(-directory, ~ coalesce(.x, 0L)))
print(colSums(counts[-1]))
print(hits)
data.table::fwrite(counts, file.path(out, "grant_search.tsv"), sep = "\t")
data.table::fwrite(hits, file.path(out, "search_hits.tsv"), sep = "\t")
cat("Saved counts from", nrow(counts), "available roots under", out, "\n")
