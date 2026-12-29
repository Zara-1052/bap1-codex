# 18_local_rna/historical/section_18s2_candidate_labels.R
# Why did the initial extraction stop before observing any candidate alignments?
# Unit    One selected tile and its screen label
# Inputs  18s decisions and selected cases
# Outputs 18_local_rna/historical/candidate_label_failure.txt and candidate_labels.tsv
# From research/R in mariner_env run   Rscript 18_local_rna/historical/section_18s2_candidate_labels.R

source("shared/formats.R")
out <- "18_local_rna/historical"
membership <- readRDS("18_local_rna/tables/tile_case_selection.rds")
cases <- read.delim("18_local_rna/tables/tile_cases.tsv.gz")
selected <- membership[rowSums(membership[-1]) > 0, ]
np <- reticulate::import("numpy",convert = FALSE)

# 18s2.1  Recreate the mixed string and integer failure
# The initial call omitted a default label. Its integer zero was incompatible
# with the three text alternatives before any profile or splice extraction.
labels <- names(selected)[-1]
conditions <- unname(lapply(labels,function(key) np$asarray(selected[[key]])))
before <- tryCatch(np$select(conditions,as.list(labels)),error = function(e) conditionMessage(e))
stopifnot(is.character(before),grepl("do not have a common dtype",before,fixed = TRUE))
print(before)
writeLines(before,file.path(out,"candidate_label_failure.txt"))

# 18s2.2  Use a character default and check complete assignment
# Every selected observation satisfies exactly one rule, so the default
# fixes data type but never supplies a label.
after <- array_from_file(np$select(conditions,as.list(labels),default = ""))
stopifnot(all(nzchar(after)),identical(after,cases$selection),identical(paste0("w",selected$id),cases$site_id))
result <- data.frame(selected,historical_label = NA_character_,corrected_label = after)
readr::write_tsv(result,file.path(out,"candidate_labels.tsv"),num_threads = 1)
cat("Recovered",nrow(result),"candidate labels in",out,"\n")
