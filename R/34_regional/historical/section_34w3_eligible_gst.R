# 34_regional/historical/section_34w3_eligible_gst.R
# What changed when GST was ranked only in DNA-eligible bins?
# Unit  an individual library with the original fifths held fixed
# Inputs  34d, 34v1–2 and 34w1 measurements and groups
# Outputs  34_regional/historical/eligible_gst/k36_{grid,three}_*.tsv or .tsv.gz
# Working directory  research/R. Rscript 34_regional/historical/section_34w3_eligible_gst.R
#
# Historical inconsistency. The final rank population is used in 34w2.

suppressPackageStartupMessages(library(data.table))
source("34_regional/context_libraries.R")
folder <- "34_regional/tables"
out <- "34_regional/historical/eligible_gst"
dir.create(out, showWarnings = FALSE)
d <- raw_context(folder)
profiles <- readRDS(file.path(folder,"multi25.rds"))[clean == TRUE]
metadata <- fread(file.path(folder,"multi25_metadata.tsv"),colClasses = c(batch = "character"))
choices <- readRDS(file.path(folder,"k36_groups.rds"))[c("pooled","control")]
three <- fread(file.path(folder,"k36_three_groups.tsv.gz"))

# 34w3.1  Apply the CpG threshold before the within-library ranking -------
# The first two versions retained only 87,797 bins in the ranking.
# This affects all GST cells, even when the same bins enter a given mean.
cat(sum(profiles$ncg >= 10),"eligible positions of",nrow(profiles),"clean positions\n")
results <- context_tests(d,profiles,metadata,choices,three,ranking = "eligible")
print(results$k36_grid_models[mark == "gst"])
for (name in names(results)) {
    suffix <- if (name == "k36_three_samples") ".tsv.gz" else ".tsv"
    write_precise(results[[name]],file.path(out,paste0(name,suffix)))
}
cat("Saved the early GST estimates in",out,"\n")
