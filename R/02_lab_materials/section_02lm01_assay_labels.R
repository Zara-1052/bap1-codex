# 02_lab_materials/section_02lm01_assay_labels.R
# Did the library mix include a forebrain DNA experiment?
# Unit: one submitted library label, carried through physical workbook rows.
# Inputs: the three archived lab workbooks named below.
# Outputs: Emx1 assay links, the CJF37 library roster and workbook checksums.
# Working directory: research/R
# Rscript 02_lab_materials/section_02lm01_assay_labels.R

suppressPackageStartupMessages(library(dplyr))
records <- Sys.getenv("RECORDS", "/data2/codex/work/downloads/lab_records")
files <- c(mix = "F0A4HR10D38", run = "F0AKN123DB6", batch = "F0BUUDKQQLA")
tabs <- c(mix = "Sheet1", run = "Sample Information", batch = "Sample Information")
out <- "02_lab_materials/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
workbooks <- data.frame(sheet = names(files), id = unname(files), tab = unname(tabs)) %>%
    mutate(path = file.path(records, paste0(id, ".xlsx")),
           sha256 = vapply(path, function(p) digest::digest(file = p, algo = "sha256"), ""))
data.table::fwrite(workbooks, file.path(out, "workbooks.tsv"), sep = "\t")
print(workbooks[c("sheet", "id", "tab")])

# 1. Read from row one, including blank rows. A position next to another
# assay in the planning sheet does not identify a preparation protocol.
sample_columns <- function(key) {
    i <- match(key, workbooks$sheet)
    block <- readxl::read_excel(workbooks$path[i], sheet = workbooks$tab[i],
        range = readxl::cell_limits(c(1L, 1L), c(NA_integer_, 4L)), col_names = FALSE,
        col_types = "text", trim_ws = FALSE, .name_repair = "minimal")
    data.frame(row = seq_len(nrow(block)), a = block[[1]], b = block[[2]],
               c = block[[3]], d = block[[4]])
}
mix <- sample_columns("mix")
submission <- sample_columns("run")
notes <- mix %>% filter(grepl("Bap1Emx1", c, fixed = TRUE)) %>%
    transmute(sample = trimws(c), mix_row = row, note = trimws(coalesce(b, "")))
submitted <- submission %>% filter(grepl("Bap1Emx1", a, fixed = TRUE)) %>%
    transmute(sample = trimws(a), manifest_row = row, assay = d)
print(head(notes, 2))
print(head(submitted, 2))

# 2. Require an unambiguous label across sheets. A flagged library still
# contributes to the submission roster. No RNA outcome is assumed.
mix_only <- anti_join(notes, submitted, by = "sample")
run_only <- anti_join(submitted, notes, by = "sample")
if (nrow(mix_only) + nrow(run_only) > 0) {
    print(list(mix_only = mix_only, run_only = run_only))
    stop("Check unmatched labels")
}
emx <- submitted %>% inner_join(notes, by = "sample", relationship = "one-to-one") %>%
    select(sample, mix_row, note, manifest_row, assay)
summary_by_label <- emx %>% mutate(genotype = sub(".*Bap1Emx1 (ctrl|mut) .*", "\\1", sample)) %>%
    group_by(genotype, assay) %>% summarise(submitted = n(), low = sum(note == "TOO LOW"), .groups = "drop")
print(as.data.frame(summary_by_label))
data.table::fwrite(emx, file.path(out, "emx_labels.tsv"), sep = "\t", quote = FALSE)
data.table::fwrite(summary_by_label, file.path(out, "emx_summary.tsv"), sep = "\t")

# 3. In the later submission, keep the original spelling of Crtl in the
# file key. The last three tokens identify the proposed group and mark.
# A single entry in a cell cannot establish within-group variation.
batch_sheet <- sample_columns("batch")
batch <- batch_sheet %>% filter(startsWith(trimws(a), "260812 ")) %>%
    transmute(label = gsub("[[:space:]]+", "_", trimws(a)), row, series = b, protocol = d)
tokens <- strsplit(batch$label, "_", fixed = TRUE)
if (any(lengths(tokens) != 6L)) {
    print(batch[lengths(tokens) != 6L, ])
    stop("Unexpected library label")
}
batch$panel <- vapply(tokens, `[`, "", 4L)
batch$treatment <- vapply(tokens, `[`, "", 5L)
batch$mark <- vapply(tokens, `[`, "", 6L)
stopifnot(!anyDuplicated(batch$label))
print(count(batch, panel, mark, treatment))
data.table::fwrite(batch, file.path(out, "submitted_batch.tsv"), sep = "\t")
cat("Saved", nrow(emx), "Emx1 links and", nrow(batch), "CJF37 entries under", out, "\n")
